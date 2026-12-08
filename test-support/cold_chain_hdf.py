#!/usr/bin/env python3
"""Extract mesh-only test inputs and compare cold-chain products with read-only oracles."""

import argparse
import hashlib
import json
import os
import re
import tempfile
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np

from hdf_schema import RawHeaders

AREAS = "Geometry/2D Flow Areas"
AREA_DATASETS = frozenset({
    "Perimeter",
    "Cells Center Coordinate",
    "Cells Face and Orientation Info",
    "Cells Face and Orientation Values",
    "Cells FacePoint Indexes",
    "FacePoints Coordinate",
    "Faces Cell Indexes",
    "Faces FacePoint Indexes",
    "Faces NormalUnitVector and Length",
    "Faces Perimeter Info",
    "Faces Perimeter Values",
    "FacePoints Cell Info",
    "FacePoints Cell Index Values",
    "FacePoints Face and Orientation Info",
    "FacePoints Face and Orientation Values",
    "FacePoints Is Perimeter",
})
COLLECTION_DATASETS = frozenset({
    "Cell Info", "Cell Points", "Polygon Info", "Polygon Parts", "Polygon Points",
})
AREA_ATTRIBUTES = frozenset({
    "Cell Average Size", "Cell Maximum Index", "Cell Maximum Size",
    "Cell Minimum Size", "Extents", "Min Face Length Ratio", "Data Date", "Version",
})
DATASET_ATTRIBUTES = frozenset({"Can Plot", "Column", "Feature Type", "Row"})


def check_mesh(mesh, areas):
    """Audit every object and attribute, including empty groups and root attributes."""
    expected_groups = {"/", "Geometry", AREAS, *(f"{AREAS}/{area}" for area in areas)}
    expected_datasets = {
        *(f"{AREAS}/{name}" for name in COLLECTION_DATASETS),
        *(f"{AREAS}/{area}/{name}" for area in areas for name in AREA_DATASETS),
    }
    groups = {"/"}
    datasets = set()

    def visit(name, obj):
        if isinstance(obj, h5py.Dataset):
            datasets.add(name)
            if set(obj.attrs) - DATASET_ATTRIBUTES:
                raise ValueError(f"unexpected mesh dataset attributes at {name}")
        elif isinstance(obj, h5py.Group):
            groups.add(name)
            expected = AREA_ATTRIBUTES if name.startswith(f"{AREAS}/") else set()
            if set(obj.attrs) != expected:
                raise ValueError(f"wrong mesh group attributes at {name}")
        else:
            raise ValueError(f"unexpected HDF object at {name}")

    for name, obj in hdf_objects(mesh).items():
        if name != "/":
            visit(name, obj)
    if len(mesh.attrs) or groups != expected_groups or datasets != expected_datasets:
        raise ValueError("mesh contains missing or foreign HDF objects")


def extract(reference, output):
    if output.exists():
        raise FileExistsError(output)
    fd, temp_name = tempfile.mkstemp(prefix=".mesh-", suffix=".hdf", dir=output.parent)
    os.close(fd)
    temp = Path(temp_name)
    try:
        with h5py.File(reference, "r") as source, h5py.File(temp, "w") as mesh:
            source_areas = source[AREAS]
            areas = [
                row["Name"].decode("ascii").rstrip(" \0") for row in source_areas["Attributes"]
            ]
            if not areas or len(set(areas)) != len(areas):
                raise ValueError("expected one unique name per 2D flow area")
            collection = mesh.create_group(AREAS, track_order=True)

            def copy_dataset(src, dst, name):
                dataset = src[name]
                if not isinstance(dataset, h5py.Dataset):
                    raise ValueError(f"expected a dataset at {dataset.name}")
                src.copy(dataset, dst, name=name)
                for key in set(dst[name].attrs) - DATASET_ATTRIBUTES:
                    del dst[name].attrs[key]

            for name in sorted(COLLECTION_DATASETS):
                copy_dataset(source_areas, collection, name)
            for name in areas:
                source_area = source_areas[name]
                area = collection.create_group(name)
                for key in sorted(AREA_ATTRIBUTES):
                    attr = source_area.attrs.get_id(key)
                    dtype = attr.get_type()
                    out = h5py.h5a.create(
                        area.id, key.encode("ascii"), dtype, attr.get_space(),
                    )
                    data = np.empty(attr.shape, dtype=attr.dtype)
                    attr.read(data, mtype=dtype)
                    out.write(data, mtype=dtype)
                for key in sorted(AREA_DATASETS):
                    copy_dataset(source_area, area, key)
        with h5py.File(temp, "r") as mesh:
            check_mesh(mesh, areas)
        # Both paths are in the same directory. An existing destination wins
        # even when it was created after the initial existence check.
        os.link(temp, output)
    finally:
        temp.unlink(missing_ok=True)
    return {"areas": areas, "mesh_datasets": len(COLLECTION_DATASETS) + len(areas) * len(AREA_DATASETS)}


def hdf_objects(file):
    """Walk the mesh handoff, which permits only hard links."""
    return hdf_graph(file, allow_soft=False)[0]


def hdf_graph(file, *, allow_soft=True):
    """Return every local path and its terminal link, including alias descendants."""
    objects = {"/": file}
    edges = {}

    def resolve_soft(group, key, link, active):
        edge = (h5py.h5o.get_info(group.id).addr, key)
        if edge in active:
            raise ValueError("cyclic HDF soft-link target")
        active = active | {edge}
        obj = file if link.path.startswith("/") else group
        # Resolve one component at a time so a soft link cannot cause the
        # library to open a different file through an external link.
        for part in (p for p in link.path.split("/") if p and p != "."):
            if not isinstance(obj, h5py.Group):
                raise ValueError(f"non-group component before {part!r}")
            step = obj.get(part, getlink=True)
            if isinstance(step, h5py.HardLink):
                obj = obj[part]
            elif isinstance(step, h5py.SoftLink):
                obj = resolve_soft(obj, part, step, active)
            elif step is None:
                raise ValueError(f"dangling HDF soft-link target at {part!r}")
            else:
                raise ValueError(f"unsupported HDF link type {type(step).__name__}")
        return obj

    def walk(group, prefix, ancestors):
        address = h5py.h5o.get_info(group.id).addr
        if address in ancestors:
            raise ValueError(f"cyclic HDF group at {prefix or '/'}")
        ancestors = ancestors | {address}
        for key in group:
            name = f"{prefix}/{key}" if prefix else key
            link = group.get(key, getlink=True)
            if isinstance(link, h5py.HardLink):
                obj = group[key]
                edges[name] = {"kind": "hard"}
            elif allow_soft and isinstance(link, h5py.SoftLink):
                try:
                    obj = resolve_soft(group, key, link, set())
                except ValueError as error:
                    raise ValueError(f"cannot resolve HDF soft link {name}: {error}") from error
                edges[name] = {"kind": "soft", "target": link.path}
            else:
                raise ValueError(f"unsupported HDF link at {name}: {type(link).__name__}")
            objects[name] = obj
            if isinstance(obj, h5py.Group):
                walk(obj, name, ancestors)

    walk(file, "", set())
    return objects, edges


def hard_link_aliases(objects, paths):
    # HDF5 addresses identify objects only within a file. Compare each shared
    # object by its first path in sorted order.
    first_path = {}
    aliases = {}
    for path in paths:
        address = h5py.h5o.get_info(objects[path].id).addr
        first = first_path.setdefault(address, path)
        if path != first:
            aliases[path] = first
    return aliases


def group_link_order(group):
    indexed = []
    group.id.links.iterate(indexed.append, idx_type=h5py.h5.INDEX_NAME,
                           order=h5py.h5.ITER_NATIVE)
    return {
        "creation_flags": group.id.get_create_plist().get_link_creation_order(),
        "keys": list(group.keys()),
        "native_name_iteration": [name.decode("utf-8", "surrogateescape") for name in indexed],
    }


def canonical_visits(file, scope, objects, aliases):
    # Observe the first path per alias class in name and group-key traversal.
    names = []
    start = file if scope is None else objects[scope]
    if isinstance(start, h5py.Group):
        start.visititems(lambda name, _: names.append(f"{scope}/{name}" if scope else name))
    classes = {target: target for target in aliases.values()} | aliases

    def first_paths(paths):
        visited = {}
        for path in paths:
            if path in classes:
                visited.setdefault(classes[path], path)
        return visited

    return {"visititems": first_paths(names), "group_keys": first_paths(objects)}


def group_first_hard_links(objects, edges, scope):
    # The downstream exporter traverses child groups before sibling datasets.
    visited = {}
    links = []

    def walk(path):
        obj = objects[path]
        obj_address = h5py.h5o.get_info(obj.id).addr
        first = visited.setdefault(obj_address, path)
        if first != path:
            links.append(("/" + path, "/" + first))
            return
        if isinstance(obj, h5py.Group):
            prefix = "" if path == "/" else path + "/"
            children = [prefix + name for name in obj.keys()]
            hard = [child for child in children if edges[child]["kind"] == "hard"]
            for child in sorted(hard, key=lambda name: not isinstance(objects[name], h5py.Group)):
                walk(child)

    walk(scope or "/")
    return links


def dataset_creation(dataset, datatype_message):
    dcpl = dataset.id.get_create_plist()
    return {
        "datatype_message_hex": datatype_message,
        "encoded_datatype_hex": dataset.id.get_type().encode().hex(),
        "layout": dcpl.get_layout(),
        "chunks": dataset.chunks,
        "maxshape": dataset.maxshape,
        "compression": dataset.compression,
        "compression_opts": dataset.compression_opts,
        "shuffle": dataset.shuffle,
        "fletcher32": dataset.fletcher32,
        "alloc_time": dcpl.get_alloc_time(),
        "fill_time": dcpl.get_fill_time(),
        "filters": [
            (code, flags, values, name.decode("ascii"))
            for code, flags, values, name in (dcpl.get_filter(i) for i in range(dcpl.get_nfilters()))
        ],
    }


def fill_value(dataset):
    props = dataset.id.get_create_plist()
    try:
        status = props.fill_value_defined()
        if status == h5py.h5d.FILL_VALUE_UNDEFINED:
            return {"definition": "undefined"}
        definition = {
            h5py.h5d.FILL_VALUE_DEFAULT: "default",
            h5py.h5d.FILL_VALUE_USER_DEFINED: "user_defined",
        }[status]
        value = np.zeros((), dtype=dataset.dtype)
        props.get_fill_value(value)
        return {"definition": definition, "bytes": value.tobytes().hex()}
    except (ValueError, TypeError, KeyError) as error:
        return {"definition": "invalid", "error": str(error)}


OBSERVATION_STAMP = re.compile(rb"(\d{2})([A-Za-z]{3})(\d{4}) (\d{2}):(\d{2}):(\d{2})")
ENGLISH_MONTHS = b"Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()


def valid_observation_stamp(raw):
    match = OBSERVATION_STAMP.fullmatch(raw.rstrip(b"\0"))
    if match is None:
        return False
    day, month, year, hour, minute, second = match.groups()
    try:
        datetime(int(year), ENGLISH_MONTHS.index(month.title()) + 1, int(day),
                 int(hour), int(minute), int(second))
    except ValueError:
        return False
    return True


def stat_signature(stat):
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


@contextmanager
def stable_hdf(path):
    path_signature = stat_signature(path.stat())
    with path.open("rb", buffering=0) as file:
        signature = stat_signature(os.fstat(file.fileno()))
        digest = sha256_stream(file)
        with h5py.File(file, "r") as hdf:
            yield hdf, digest, RawHeaders(file, hdf)
        try:
            unchanged = (
                sha256_stream(file) == digest
                and stat_signature(os.fstat(file.fileno())) == signature
                and stat_signature(path.stat()) == path_signature
            )
        except FileNotFoundError as error:
            raise ValueError(f"comparison input changed: {path}") from error
        if not unchanged:
            raise ValueError(f"comparison input changed: {path}")


def compare(reference, product, allow_observational=False, scope=None):
    differences = []
    observational = []
    fill_pairs = 0
    fill_differences = 0
    datasets = 0
    attributes = 0
    group_pairs = 0
    group_differences = 0
    canonical_differences = 0
    dataset_creation_differences = 0
    attribute_datatype_differences = 0
    with (
        stable_hdf(reference) as (oracle, reference_sha, oracle_headers),
        stable_hdf(product) as (generated, product_sha, product_headers),
    ):
        expected, expected_edges = hdf_graph(oracle)
        actual, actual_edges = hdf_graph(generated)
        scope = (scope.strip("/") or None) if scope is not None else None
        if scope is not None and (scope not in expected or scope not in actual):
            raise ValueError(f"comparison scope does not exist in both files: {scope}")
        paths = sorted(
            name for name in expected.keys() | actual.keys()
            if scope is None or name == scope or name.startswith(scope + "/")
        )
        common = [name for name in paths if name in expected and name in actual]
        edge_paths = [name for name in paths if name != "/"]
        edge_differences = 0
        for path in edge_paths:
            left, right = expected_edges.get(path), actual_edges.get(path)
            if left != right:
                edge_differences += 1
                # The object comparison reports missing and unexpected paths.
                if left is None or right is None:
                    continue
                differences.append({
                    "object": path,
                    "reason": "link type or target",
                    "reference_link": left,
                    "product_link": right,
                })

        reference_links = hard_link_aliases(expected, common)
        product_links = hard_link_aliases(actual, common)
        alias_paths = sorted(reference_links.keys() | product_links.keys())
        soft_paths = {
            path for edges in (expected_edges, actual_edges)
            for path, link in edges.items() if link["kind"] == "soft"
        }
        hard_only = [
            name for name in common
            if not any(name == soft or name.startswith(soft + "/") for soft in soft_paths)
        ]
        hard_reference = hard_link_aliases(expected, hard_only)
        hard_product = hard_link_aliases(actual, hard_only)
        hard_paths = hard_reference.keys() | hard_product.keys()
        hard_differences = sum(hard_reference.get(p) != hard_product.get(p) for p in hard_paths)
        matched_aliases = {
            path: target for path, target in hard_reference.items()
            if hard_product.get(path) == target
        }
        reference_visits = canonical_visits(oracle, scope, expected, matched_aliases)
        product_visits = canonical_visits(generated, scope, actual, matched_aliases)
        for traversal, visits in reference_visits.items():
            for target, left in visits.items():
                right = product_visits[traversal].get(target)
                if left != right:
                    canonical_differences += 1
                    differences.append({
                        "object": target,
                        "reason": "canonical hard-link first visit",
                        "traversal": traversal,
                        "reference": left,
                        "product": right,
                    })
        alias_differences = 0
        for path in alias_paths:
            left, right = reference_links.get(path), product_links.get(path)
            if left != right:
                alias_differences += 1
                differences.append({
                    "object": path,
                    "reason": "hard-link identity" if path in hard_paths else "object alias identity",
                    "reference_target": left,
                    "product_target": right,
                })
        reference_group_first = group_first_hard_links(expected, expected_edges, scope)
        product_group_first = group_first_hard_links(actual, actual_edges, scope)
        group_first_differs = reference_group_first != product_group_first
        if group_first_differs and not alias_differences and not edge_differences:
            differences.append({
                "reason": "group-first hard-link traversal",
                "reference": reference_group_first,
                "product": product_group_first,
            })
        for name in paths:
            if name not in expected or name not in actual:
                differences.append({"object": name, "reason": "unexpected" if name in actual else "missing"})
                continue
            a, b = expected[name], actual[name]
            if isinstance(a, h5py.Dataset) != isinstance(b, h5py.Dataset):
                differences.append({"object": name, "reason": "object type"})
                continue
            raw_a, attr_types_a = oracle_headers.types(a)
            raw_b, attr_types_b = product_headers.types(b)
            if isinstance(a, h5py.Dataset):
                datasets += 1
                left = dataset_creation(a, raw_a)
                right = dataset_creation(b, raw_b)
                mismatches = {
                    key: {"reference": value, "product": right[key]}
                    for key, value in left.items()
                    if value != right[key]
                }
                if mismatches:
                    dataset_creation_differences += 1
                    differences.append({
                        "object": name,
                        "reason": "dataset creation properties or datatype message",
                        "fields": mismatches,
                    })
                dtype = a.id.get_type()
                if a.shape != b.shape or dtype != b.id.get_type():
                    differences.append({"object": name, "reason": "dataset type or shape"})
                else:
                    # Use the file type in memory, so padding and floating-point bits survive.
                    av = np.zeros(a.shape, dtype=a.dtype)
                    bv = np.zeros(b.shape, dtype=b.dtype)
                    if av.size:
                        a.id.read(h5py.h5s.ALL, h5py.h5s.ALL, av, mtype=dtype)
                        b.id.read(h5py.h5s.ALL, h5py.h5s.ALL, bv, mtype=dtype)
                    if av.tobytes() != bv.tobytes():
                        differences.append({"object": name, "reason": "dataset bytes"})
                    fill_pairs += 1
                    af, bf = fill_value(a), fill_value(b)
                    if af != bf or af["definition"] == "invalid":
                        fill_differences += 1
                        differences.append({
                            "object": name,
                            "reason": "dataset fill value",
                            "reference": af,
                            "product": bf,
                        })
            if isinstance(a, h5py.Group):
                group_pairs += 1
                left, right = group_link_order(a), group_link_order(b)
                if left != right:
                    group_differences += 1
                    differences.append({
                        "object": name,
                        "reason": "group creation flags or link order",
                        "reference": left,
                        "product": right,
                    })
            for key in sorted(set(a.attrs) | set(b.attrs)):
                attributes += 1
                attr = f"{name}@{key}"
                if key not in a.attrs or key not in b.attrs:
                    differences.append({"attribute": attr, "reason": "unexpected" if key in b.attrs else "missing"})
                    continue
                if attr_types_a[key] != attr_types_b[key]:
                    attribute_datatype_differences += 1
                    differences.append({
                        "attribute": attr,
                        "reason": "attribute datatype message",
                        "reference": attr_types_a[key],
                        "product": attr_types_b[key],
                    })
                aa, ba = a.attrs.get_id(key), b.attrs.get_id(key)
                dtype = aa.get_type()
                if aa.shape != ba.shape or dtype != ba.get_type():
                    differences.append({"attribute": attr, "reason": "attribute type or shape"})
                else:
                    av = np.zeros(aa.shape, dtype=aa.dtype)
                    bv = np.zeros(ba.shape, dtype=ba.dtype)
                    aa.read(av, mtype=dtype)
                    ba.read(bv, mtype=dtype)
                    left, right = av.tobytes(), bv.tobytes()
                    if left != right:
                        is_timestamp = (
                            name == "Geometry"
                            or name.startswith("Geometry/2D Flow Areas/")
                        ) and (
                            key in {"Geometry Time", "Property Tables Last Computed"}
                            or key.endswith((" File Date", " Date Last Modified"))
                        )
                        if (
                            allow_observational
                            and is_timestamp
                            and valid_observation_stamp(left)
                            and valid_observation_stamp(right)
                        ):
                            observational.append(attr)
                        else:
                            differences.append({"attribute": attr, "reason": "attribute bytes"})
    return {
        "reference_sha256": reference_sha,
        "product_sha256": product_sha,
        "dataset_pairs": datasets,
        "fill_value_pairs": fill_pairs,
        "fill_value_differences": fill_differences,
        "hard_link_alias_pairs": len(hard_paths),
        "hard_link_alias_differences": hard_differences,
        "link_graph": {
            "paths_compared": len(edge_paths),
            "link_differences": edge_differences,
            "alias_paths_compared": len(alias_paths),
            "alias_differences": alias_differences,
            "reference_aliases": reference_links,
            "product_aliases": product_links,
            "group_first": {
                "matches": not group_first_differs,
                "reference": reference_group_first,
                "product": product_group_first,
            },
            "reference_soft_links": {
                path: expected_edges[path]["target"] for path in edge_paths
                if path in expected_edges and expected_edges[path]["kind"] == "soft"
            },
            "product_soft_links": {
                path: actual_edges[path]["target"] for path in edge_paths
                if path in actual_edges and actual_edges[path]["kind"] == "soft"
            },
        },
        "group_link_order": {
            "pairs": group_pairs,
            "differences": group_differences,
        },
        "canonical_visits": {
            "differences": canonical_differences,
            "reference": reference_visits,
            "product": product_visits,
        },
        "dataset_creation": {
            "pairs": datasets,
            "differences": dataset_creation_differences,
        },
        "attribute_datatype_differences": attribute_datatype_differences,
        "attribute_pairs": attributes,
        "differences": differences,
        "observational_timestamp_differences": observational,
        "scope": scope,
        "identical": not differences,
    }


def sha256_stream(file):
    file.seek(0)
    digest = hashlib.sha256()
    for chunk in iter(lambda: file.read(1 << 20), b""):
        digest.update(chunk)
    file.seek(0)
    return digest.hexdigest()


def sha256(path):
    with path.open("rb") as file:
        return sha256_stream(file)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="command", required=True)
    strip = commands.add_parser("extract", help="copy only mesh-owned inputs")
    strip.add_argument("reference", type=Path)
    strip.add_argument("output", type=Path)
    check = commands.add_parser("compare", help="check dataset bytes, fill values, link graph and attributes")
    check.add_argument("reference", type=Path)
    check.add_argument("product", type=Path)
    check.add_argument("--receipt", type=Path)
    check.add_argument("--allow-observational", action="store_true",
                       help="allow different valid timestamps with identical types")
    check.add_argument("--scope", help="compare only the subtree at this absolute HDF path")
    args = cli.parse_args()
    if args.command == "extract":
        report = extract(args.reference, args.output)
        report["mesh_sha256"] = sha256(args.output)
    else:
        report = compare(args.reference, args.product, args.allow_observational, args.scope)
    payload = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.command == "compare" and args.receipt is not None:
        with args.receipt.open("x", encoding="utf-8", newline="\n") as receipt:
            receipt.write(payload)
    print(payload, end="")
    return 0 if report.get("identical", True) else 1


if __name__ == "__main__":
    raise SystemExit(main())
