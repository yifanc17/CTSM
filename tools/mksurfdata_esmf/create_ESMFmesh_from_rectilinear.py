#!/usr/bin/env python3
# [YC DEV03 BEGIN] Historical chunked ESMF source-mesh generator

import argparse
import shutil
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from netCDF4 import Dataset


INT32_MAX = np.iinfo(np.int32).max
COORDINATE_ATOL = 1.0e-10
OUTPUT_FORMAT = "NETCDF4"
OUTPUT_CHUNK_TARGET_BYTES = 8 * 2**20
MASK_CACHE_BYTES = 256 * 2**20


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Create an ESMF mesh from a global rectilinear latitude-longitude "
            "dataset without constructing the full mesh in memory."
        )
    )
    parser.add_argument("--input-data", type=Path, required=True)
    parser.add_argument("--output-mesh", type=Path, required=True)
    parser.add_argument("--latitude", default="lat")
    parser.add_argument("--longitude", default="lon")
    parser.add_argument("--mask", default="LANDMASK")
    parser.add_argument("--chunk-rows", type=int, default=256)
    parser.add_argument("--progress-interval", type=int, default=2)
    parser.add_argument("--include-center-coordinates", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args()


def read_coordinate(dataset, name):
    if name not in dataset.variables:
        raise ValueError(f"Input dataset does not contain coordinate {name!r}.")

    variable = dataset.variables[name]
    if variable.dimensions != (name,):
        raise ValueError(
            f"Coordinate {name!r} has dimensions {variable.dimensions}; "
            f"expected ({name!r},)."
        )

    values = np.asarray(variable[:], dtype=np.float64)
    if values.ndim != 1 or values.size < 2:
        raise ValueError(f"Coordinate {name!r} must contain at least two values.")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"Coordinate {name!r} contains non-finite values.")
    if not np.all(np.diff(values) > 0.0):
        raise ValueError(f"Coordinate {name!r} must be strictly increasing.")
    return values


def calculate_latitude_edges(latitudes):
    edges = np.empty(latitudes.size + 1, dtype=np.float64)
    edges[1:-1] = 0.5 * (latitudes[:-1] + latitudes[1:])
    edges[0] = max(-90.0, latitudes[0] - 0.5 * (latitudes[1] - latitudes[0]))
    edges[-1] = min(
        90.0,
        latitudes[-1] + 0.5 * (latitudes[-1] - latitudes[-2]),
    )

    if edges[0] > -90.0 + COORDINATE_ATOL:
        raise ValueError(
            "Latitude centers do not describe a global grid reaching the South Pole."
        )
    if edges[-1] < 90.0 - COORDINATE_ATOL:
        raise ValueError(
            "Latitude centers do not describe a global grid reaching the North Pole."
        )
    if not np.all(np.diff(edges) > 0.0):
        raise ValueError("Derived latitude edges are not strictly increasing.")
    return edges


def calculate_longitude_edges(longitudes):
    cyclic_gap = longitudes[0] + 360.0 - longitudes[-1]
    if cyclic_gap <= 0.0:
        raise ValueError(
            "Longitude centers must span one increasing 360-degree cycle."
        )

    edges = np.empty(longitudes.size + 1, dtype=np.float64)
    edges[0] = longitudes[0] - 0.5 * cyclic_gap
    edges[1:-1] = 0.5 * (longitudes[:-1] + longitudes[1:])
    edges[-1] = edges[0] + 360.0

    if not np.all(np.diff(edges) > 0.0):
        raise ValueError("Derived longitude edges are not strictly increasing.")
    if not np.isclose(edges[-1] - edges[0], 360.0, rtol=0.0, atol=COORDINATE_ATOL):
        raise ValueError("Derived longitude edges do not span exactly 360 degrees.")
    return edges


def validate_mask_variable(dataset, mask_name, latitude_name, longitude_name):
    if mask_name not in dataset.variables:
        raise ValueError(f"Input dataset does not contain mask {mask_name!r}.")

    mask = dataset.variables[mask_name]
    expected_dimensions = (latitude_name, longitude_name)
    if mask.dimensions != expected_dimensions:
        raise ValueError(
            f"Mask {mask_name!r} has dimensions {mask.dimensions}; "
            f"expected {expected_dimensions}."
        )
    return mask


def validate_global_sizes(latitude_count, longitude_count):
    element_count = latitude_count * longitude_count
    node_count = (latitude_count + 1) * longitude_count

    if element_count > INT32_MAX:
        raise ValueError(
            f"The mesh has {element_count} elements, exceeding the signed "
            f"32-bit ESMF identifier limit of {INT32_MAX}."
        )
    if node_count > INT32_MAX:
        raise ValueError(
            f"The mesh has {node_count} nodes, exceeding the signed "
            f"32-bit ESMF identifier limit of {INT32_MAX}."
        )
    return element_count, node_count


def estimated_output_size(element_count, node_count, include_center_coordinates):
    node_coordinate_bytes = node_count * 2 * np.dtype(np.float64).itemsize
    connectivity_bytes = element_count * 4 * np.dtype(np.int32).itemsize
    connection_count_bytes = element_count * np.dtype(np.int8).itemsize
    center_coordinate_bytes = (
        element_count * 2 * np.dtype(np.float64).itemsize
        if include_center_coordinates
        else 0
    )
    mask_bytes = element_count * np.dtype(np.int32).itemsize
    return (
        node_coordinate_bytes
        + connectivity_bytes
        + connection_count_bytes
        + center_coordinate_bytes
        + mask_bytes
    )


def validate_destination(output_path, estimated_bytes):
    if output_path.exists():
        raise FileExistsError(
            f"Output already exists; refusing to overwrite it: {output_path}"
        )
    if not output_path.parent.is_dir():
        raise FileNotFoundError(
            f"Output directory does not exist: {output_path.parent}"
        )

    free_bytes = shutil.disk_usage(output_path.parent).free
    required_bytes = int(estimated_bytes * 1.05)
    if free_bytes < required_bytes:
        raise OSError(
            f"Insufficient free space in {output_path.parent}: "
            f"need at least {required_bytes / 2**30:.2f} GiB but "
            f"only {free_bytes / 2**30:.2f} GiB is available."
        )


def create_output_dataset(
    output_path,
    input_path,
    latitude_name,
    longitude_name,
    mask_name,
    latitude_count,
    longitude_count,
    element_count,
    node_count,
    processing_chunk_rows,
    include_center_coordinates,
):
    dataset = Dataset(output_path, mode="w", format=OUTPUT_FORMAT)
    dataset.set_fill_off()

    dataset.createDimension("nodeCount", node_count)
    dataset.createDimension("elementCount", element_count)
    dataset.createDimension("maxNodePElement", 4)
    dataset.createDimension("coordDim", 2)
    dataset.createDimension("origGridRank", 2)

    original_grid_dims = dataset.createVariable(
        "origGridDims", "i4", ("origGridRank",), fill_value=False
    )
    original_grid_dims[:] = np.array(
        [longitude_count, latitude_count], dtype=np.int32
    )

    storage_chunk_rows = storage_rows_per_chunk(
        longitude_count, processing_chunk_rows
    )
    node_chunk_size = min(storage_chunk_rows * longitude_count, node_count)
    element_chunk_size = min(
        storage_chunk_rows * longitude_count, element_count
    )

    node_coordinates = dataset.createVariable(
        "nodeCoords",
        "f8",
        ("nodeCount", "coordDim"),
        fill_value=False,
        chunksizes=(node_chunk_size, 2),
    )
    node_coordinates.units = "degrees"

    element_connectivity = dataset.createVariable(
        "elementConn",
        "i4",
        ("elementCount", "maxNodePElement"),
        fill_value=np.int32(-1),
        chunksizes=(element_chunk_size, 4),
    )
    element_connectivity.long_name = (
        "Node indices that define the element connectivity"
    )

    connection_count = dataset.createVariable(
        "numElementConn",
        "i1",
        ("elementCount",),
        fill_value=False,
        chunksizes=(element_chunk_size,),
    )
    connection_count.long_name = "Number of nodes per element"

    if include_center_coordinates:
        center_coordinates = dataset.createVariable(
            "centerCoords",
            "f8",
            ("elementCount", "coordDim"),
            fill_value=False,
            chunksizes=(element_chunk_size, 2),
        )
        center_coordinates.units = "degrees"

    element_mask = dataset.createVariable(
        "elementMask",
        "i4",
        ("elementCount",),
        fill_value=False,
        chunksizes=(element_chunk_size,),
    )
    element_mask.units = "unitless"

    dataset.gridType = "unstructured mesh"
    dataset.version = "0.9"
    dataset.conventions = "ESMFMESH"
    dataset.inputFile = str(input_path)
    dataset.latitudeCoordinate = latitude_name
    dataset.longitudeCoordinate = longitude_name
    dataset.maskVariable = mask_name
    dataset.maskConversion = "elementMask is 1 where source mask is greater than 0"
    dataset.centerCoordinatesIncluded = np.int8(include_center_coordinates)
    dataset.timeGenerated = datetime.now(timezone.utc).isoformat()
    dataset.generator = Path(__file__).name
    dataset.generationComplete = np.int8(0)
    return dataset


def storage_rows_per_chunk(longitude_count, processing_chunk_rows):
    bytes_per_row = longitude_count * 4 * np.dtype(np.int32).itemsize
    target_rows = max(1, OUTPUT_CHUNK_TARGET_BYTES // bytes_per_row)
    storage_rows = min(processing_chunk_rows, target_rows)
    while processing_chunk_rows % storage_rows != 0:
        storage_rows -= 1
    return storage_rows


def print_progress(label, completed, total, start_time):
    elapsed_seconds = time.monotonic() - start_time
    rows_per_second = completed / elapsed_seconds
    remaining_seconds = (total - completed) / rows_per_second
    print(
        f"{label}: {completed:,}/{total:,} rows "
        f"({100.0 * completed / total:.1f}%), "
        f"elapsed {elapsed_seconds / 60.0:.1f} min, "
        f"ETA {remaining_seconds / 60.0:.1f} min",
        flush=True,
    )


def write_node_coordinates(
    dataset,
    longitude_edges,
    latitude_edges,
    chunk_rows,
    progress_interval,
):
    longitude_nodes = np.mod(longitude_edges[:-1], 360.0)
    longitude_nodes[
        np.isclose(
            longitude_nodes,
            360.0,
            rtol=0.0,
            atol=COORDINATE_ATOL,
        )
    ] = 0.0
    longitude_count = longitude_nodes.size
    node_coordinates = dataset.variables["nodeCoords"]
    total_rows = latitude_edges.size
    start_time = time.monotonic()

    for chunk_number, row_start in enumerate(range(0, total_rows, chunk_rows), start=1):
        row_stop = min(row_start + chunk_rows, total_rows)
        row_count = row_stop - row_start
        output_start = row_start * longitude_count
        output_stop = row_stop * longitude_count
        coordinates = np.empty(
            (row_count, longitude_count, 2), dtype=np.float64
        )
        coordinates[:, :, 0] = longitude_nodes
        coordinates[:, :, 1] = latitude_edges[row_start:row_stop, None]
        node_coordinates[output_start:output_stop, :] = coordinates.reshape(-1, 2)

        if chunk_number % progress_interval == 0 or row_stop == total_rows:
            print_progress("Node rows", row_stop, total_rows, start_time)


def read_mask_chunk(mask_variable, row_start, row_stop):
    values = np.asarray(mask_variable[row_start:row_stop, :])
    if not np.all(np.isfinite(values)):
        raise ValueError(
            f"Mask contains non-finite values in latitude rows "
            f"{row_start}:{row_stop}."
        )
    if values.min() < 0 or values.max() > 1:
        raise ValueError(
            f"Mask contains values outside the inclusive range 0 to 1 in rows "
            f"{row_start}:{row_stop}."
        )
    return (values > 0).astype(np.int32).reshape(-1)


def write_elements(
    dataset,
    mask_variable,
    longitudes,
    latitudes,
    chunk_rows,
    progress_interval,
):
    longitude_count = longitudes.size
    latitude_count = latitudes.size
    longitude_indices = np.arange(longitude_count, dtype=np.int32)
    east_indices = np.roll(longitude_indices, -1)
    east_indices[-1] = 0

    element_connectivity = dataset.variables["elementConn"]
    connection_count = dataset.variables["numElementConn"]
    center_coordinates = dataset.variables.get("centerCoords")
    element_mask = dataset.variables["elementMask"]

    start_time = time.monotonic()
    for chunk_number, row_start in enumerate(
        range(0, latitude_count, chunk_rows), start=1
    ):
        row_stop = min(row_start + chunk_rows, latitude_count)
        row_count = row_stop - row_start
        output_start = row_start * longitude_count
        output_stop = row_stop * longitude_count
        south_offsets = (
            np.arange(row_start, row_stop, dtype=np.int32)[:, None]
            * longitude_count
        )
        north_offsets = south_offsets + longitude_count

        connectivity = np.empty(
            (row_count, longitude_count, 4), dtype=np.int32
        )
        connectivity[:, :, 0] = south_offsets + longitude_indices + 1
        connectivity[:, :, 1] = south_offsets + east_indices + 1
        connectivity[:, :, 2] = north_offsets + east_indices + 1
        connectivity[:, :, 3] = north_offsets + longitude_indices + 1

        element_connectivity[output_start:output_stop, :] = connectivity.reshape(
            -1, 4
        )
        connection_count[output_start:output_stop] = np.int8(4)
        if center_coordinates is not None:
            coordinates = np.empty(
                (row_count, longitude_count, 2), dtype=np.float64
            )
            coordinates[:, :, 0] = longitudes
            coordinates[:, :, 1] = latitudes[row_start:row_stop, None]
            center_coordinates[output_start:output_stop, :] = coordinates.reshape(
                -1, 2
            )
        element_mask[output_start:output_stop] = read_mask_chunk(
            mask_variable, row_start, row_stop
        )

        if chunk_number % progress_interval == 0 or row_stop == latitude_count:
            print_progress("Element rows", row_stop, latitude_count, start_time)


def validate_output(
    output_path,
    element_count,
    node_count,
    longitude_count,
    latitude_count,
    include_center_coordinates,
):
    with Dataset(output_path, mode="r") as dataset:
        expected_dimensions = {
            "nodeCount": node_count,
            "elementCount": element_count,
            "maxNodePElement": 4,
            "coordDim": 2,
            "origGridRank": 2,
        }
        for name, expected_size in expected_dimensions.items():
            actual_size = len(dataset.dimensions[name])
            if actual_size != expected_size:
                raise ValueError(
                    f"Output dimension {name!r} is {actual_size}; "
                    f"expected {expected_size}."
                )

        expected_variables = {
            "origGridDims",
            "nodeCoords",
            "elementConn",
            "numElementConn",
            "elementMask",
        }
        if include_center_coordinates:
            expected_variables.add("centerCoords")
        missing_variables = expected_variables - set(dataset.variables)
        if missing_variables:
            raise ValueError(
                f"Output is missing variables: {sorted(missing_variables)}"
            )

        np.testing.assert_array_equal(
            dataset.variables["origGridDims"][:],
            np.array([longitude_count, latitude_count], dtype=np.int32),
        )
        if int(dataset.generationComplete) != 1:
            raise ValueError("Output was not marked as completely generated.")


def create_mesh(args):
    if args.chunk_rows <= 0:
        raise ValueError("--chunk-rows must be positive.")
    if args.progress_interval <= 0:
        raise ValueError("--progress-interval must be positive.")
    if not args.input_data.is_file():
        raise FileNotFoundError(f"Input data file does not exist: {args.input_data}")

    with Dataset(args.input_data, mode="r") as input_dataset:
        input_dataset.set_auto_maskandscale(False)
        latitudes = read_coordinate(input_dataset, args.latitude)
        longitudes = read_coordinate(input_dataset, args.longitude)
        latitude_edges = calculate_latitude_edges(latitudes)
        longitude_edges = calculate_longitude_edges(longitudes)
        mask_variable = validate_mask_variable(
            input_dataset,
            args.mask,
            args.latitude,
            args.longitude,
        )
        if mask_variable.chunking() != "contiguous":
            mask_variable.set_var_chunk_cache(
                size=MASK_CACHE_BYTES,
                nelems=1_000_003,
                preemption=0.75,
            )

        element_count, node_count = validate_global_sizes(
            latitudes.size, longitudes.size
        )
        estimated_bytes = estimated_output_size(
            element_count,
            node_count,
            args.include_center_coordinates,
        )
        validate_destination(args.output_mesh, estimated_bytes)

        print(f"Input: {args.input_data}")
        print(f"Output: {args.output_mesh}")
        print(f"Grid: {longitudes.size:,} longitudes x {latitudes.size:,} latitudes")
        print(f"Elements: {element_count:,}")
        print(f"Nodes: {node_count:,}")
        print(f"Estimated output size: {estimated_bytes / 2**30:.2f} GiB")
        print(f"Output format: {OUTPUT_FORMAT} (uncompressed, chunked)")
        print(
            "Center coordinates: "
            f"{'included' if args.include_center_coordinates else 'omitted'}"
        )

        if args.dry_run:
            print("Dry run complete; no mesh file was created.")
            return

        output_dataset = create_output_dataset(
            args.output_mesh,
            args.input_data,
            args.latitude,
            args.longitude,
            args.mask,
            latitudes.size,
            longitudes.size,
            element_count,
            node_count,
            args.chunk_rows,
            args.include_center_coordinates,
        )
        try:
            write_node_coordinates(
                output_dataset,
                longitude_edges,
                latitude_edges,
                args.chunk_rows,
                args.progress_interval,
            )
            write_elements(
                output_dataset,
                mask_variable,
                longitudes,
                latitudes,
                args.chunk_rows,
                args.progress_interval,
            )
            output_dataset.generationComplete = np.int8(1)
            output_dataset.sync()
        finally:
            output_dataset.close()

    validate_output(
        args.output_mesh,
        element_count,
        node_count,
        longitudes.size,
        latitudes.size,
        args.include_center_coordinates,
    )
    print(f"Created ESMF mesh: {args.output_mesh}")


def main():
    create_mesh(parse_args())


if __name__ == "__main__":
    main()
# [YC DEV03 END]
