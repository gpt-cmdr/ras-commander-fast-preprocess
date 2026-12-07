"""Prepare a single legacy Levee1 layer with RAS Commander and HEC-RAS 7.0.2."""

import argparse
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py


RELEASE = "7.0.2"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def prepare(rasmap, terrain, timeout=None):
    from ras_commander import RasMap
    try:
        from ras_commander.native.terrain_export_host import prepare_modification_tin
    except ImportError as exc:
        raise RuntimeError(
            "Use the RAS Commander source revision with prepare_modification_tin "
            "linked in docs/validation.md."
        ) from exc

    registered = RasMap.list_terrain_layers(rasmap)["resolved_path"]
    if sum(Path(path).resolve() == terrain for path in registered if path) != 1:
        raise ValueError("Expected the terrain to be registered once in the RAS Mapper project")
    source_hash = sha256(terrain)
    rasmap_hash = sha256(rasmap)
    with h5py.File(terrain, "r") as hdf:
        layers = hdf["Modifications"]
        if len(layers) != 1:
            raise ValueError("Expected a terrain with exactly one modification layer")
        name, layer = next(iter(layers.items()))
        if (
            layer.attrs.get("Type") not in (b"Levee1", "Levee1")
            or layer.attrs.get("Subtype") not in (b"Levee", "Levee")
            or layer["Attributes"].shape != (1,)
        ):
            raise ValueError("Expected one legacy Levee1 feature with subtype Levee")

    output = terrain.with_name(terrain.name + ".levee1.json")
    with TemporaryDirectory(prefix="prepare-levee1-", dir=output.parent) as temp:
        work = Path(temp)
        result = prepare_modification_tin(
            rasmap, terrain, name, RELEASE, "prepare_levee", work, timeout=timeout
        )
        if sha256(terrain) != source_hash or sha256(rasmap) != rasmap_hash:
            raise ValueError("Source terrain HDF or RAS Mapper project changed during preparation")
        if not result["points"] or not result["triangles"]:
            raise ValueError("HEC-RAS returned an empty Levee1 TIN")
        staged = work / output.name
        staged.write_text(
            json.dumps(
                {
                    "release": RELEASE,
                    "layer": name,
                    "terrain_sha256": source_hash,
                    "rasmap_sha256": rasmap_hash,
                    "points": result["points"],
                    "triangles": result["triangles"],
                },
                allow_nan=False,
            )
            + "\n",
            encoding="utf-8",
        )
        os.replace(staged, output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rasmap", type=Path)
    parser.add_argument("terrain_hdf", type=Path)
    parser.add_argument(
        "--timeout",
        type=float,
        default=None,
        help="Optional timeout in seconds (default: unlimited).",
    )
    args = parser.parse_args()
    print(
        prepare(
            args.rasmap.resolve(strict=True),
            args.terrain_hdf.resolve(strict=True),
            timeout=args.timeout,
        )
    )


if __name__ == "__main__":
    main()
