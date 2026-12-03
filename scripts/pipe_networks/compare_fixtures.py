"""Record Rust/native pipe dataset comparisons and verify source fixtures stayed byte-identical."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling helper under python -I
from write_back import write_back  # noqa: E402


def hash_file(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def dataset_hashes(path, prefix):
    results = {}
    with h5py.File(path) as geometry:
        def add(name, obj):
            if isinstance(obj, h5py.Dataset) and name.startswith(prefix):
                signature = repr((obj.shape, obj.dtype.descr)).encode()
                results[name] = hashlib.sha256(signature + obj[()].tobytes()).hexdigest()
        geometry.visititems(add)
    return results


def equal_datasets(first, second):
    return {name: name in first and name in second and first[name] == second[name]
            for name in sorted(first.keys() | second.keys())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--case", action="append", help="Compare only the named case (repeatable)")
    parser.add_argument("--round-trip", action="store_true", help="Compare candidate HDF write-back")
    parser.add_argument("--terrain", type=Path, help="Terrain HDF for detached geometries")
    args = parser.parse_args()
    results = {}
    davis_reference = args.fixtures / "davis/native.hdf"
    davis = (dataset_hashes(davis_reference, "Geometry/2D Flow Areas/")
             if davis_reference.is_file() else None)
    receipts = (sorted(args.fixtures.glob("*/receipt.json")) if args.case is None
                else [args.fixtures / case / "receipt.json" for case in args.case])
    for receipt_file in receipts:
        directory = receipt_file.parent
        receipt = json.loads(receipt_file.read_text())
        oracle = directory / "native.hdf"
        # Stage-C fixtures keep only the native geometry (its text input is input.g##).
        source = directory / "input.hdf" if (directory / "input.hdf").is_file() else oracle
        argv = [str(args.exe.resolve()), "pipes", str(source), "--allow-unqualified-component",
                "pump-stations"]
        # A fixture with a modified terrain carries its own copy.
        own_terrain = directory / "terrain" / "Terrain (1).hdf"
        terrain = own_terrain if own_terrain.is_file() else args.terrain
        if terrain:
            argv.extend(["--terrain", str(terrain)])
        paths = [source] if source != oracle else []
        if all(receipt["native_success"]):
            argv.extend(["--compare-to", str(oracle)])
            paths.append(oracle)
        before = [hash_file(p) for p in paths]
        with TemporaryDirectory(prefix="p1-", dir=args.report.parent) as temp:
            bundle = Path(temp) / "bundle"
            if args.round_trip:
                argv.extend(["--out", str(bundle)])
            proc = subprocess.run(argv, capture_output=True, text=True, check=False)
            round_trip = None
            if args.round_trip and proc.returncode == 0 and oracle.is_file():
                candidate = Path(temp) / "candidate.hdf"
                write_back(bundle, candidate)
                pipe = equal_datasets(dataset_hashes(oracle, "Geometry/Pipe "),
                                      dataset_hashes(candidate, "Geometry/Pipe "))
                source_2d = dataset_hashes(source, "Geometry/2D Flow Areas/")
                round_trip = {
                    "pipe_vs_native": pipe,
                    "pump_vs_native": equal_datasets(
                        dataset_hashes(oracle, "Geometry/Pump Stations/"),
                        dataset_hashes(candidate, "Geometry/Pump Stations/"),
                    ),
                    "2d_vs_source": equal_datasets(source_2d, dataset_hashes(candidate, "Geometry/2D Flow Areas/")),
                }
            if proc.returncode != 0 and bundle.exists():
                raise RuntimeError(f"pipe refusal wrote a bundle for {directory.name}")
        after = [hash_file(p) for p in paths]
        result = {
            "native": receipt,
            "rust_exit": proc.returncode,
            "input_files_byte_identical": before == after,
        }
        if terrain:
            result["terrain"] = str(terrain)
        if proc.returncode == 0:
            result["rust"] = json.loads(proc.stdout)
            if round_trip is not None:
                result["write_back"] = round_trip
            if oracle.is_file():
                two_d = dataset_hashes(oracle, "Geometry/2D Flow Areas/")
                if davis is not None:
                    result["native_2d_vs_davis"] = equal_datasets(davis, two_d)
                network_groups = [f"Geometry/Pipe Networks/{row['network']}/"
                                  for row in result["rust"]["pipe_networks"]]
                prefix = "Geometry/Pipe "
                first, second = (dataset_hashes(p, prefix) for p in (source, oracle))
                unchanged = equal_datasets(first, second)
                profile_names = result["rust"].get("conduit_terrain_profiles", {})
                result["authored_pipe_datasets"] = {
                    name: {"generated": False, "source_matches_native": same}
                    for name, same in unchanged.items()
                    if name.removeprefix("Geometry/Pipe Conduits/") not in profile_names
                    and not any(name.startswith(g) for g in network_groups)
                }
        else:
            result["rust_error"] = proc.stderr.splitlines()[-1]
        if before != after:
            raise RuntimeError(f"pipe qualification modified a read-only fixture {directory.name}")
        results[directory.name] = result
        print(directory.name, proc.returncode, flush=True)
    args.report.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
