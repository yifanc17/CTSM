#!/usr/bin/env python3
# [YC DEV03 BEGIN] ESMF source-mesh validation

import argparse
import time
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

from create_ESMFmesh_from_rectilinear import (
    calculate_latitude_edges,
    calculate_longitude_edges,
    read_coordinate,
)


INT32_MAX = np.iinfo(np.int32).max
COORDINATE_ATOL = 1.0e-10
REQUIRED_DIMENSIONS = {
    "maxNodePElement": 4,
    "coordDim": 2,
    "origGridRank": 2,
}
REQUIRED_VARIABLES = {
    "origGridDims",
    "nodeCoords",
    "elementConn",
    "numElementConn",
    "elementMask",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Validate a rectilinear ESMF mesh and diagnose signed 32-bit "
            "parallel-reader limits."
        )
    )
    parser.add_argument("--mesh", type=Path, required=True)
    parser.add_argument("--input-data", type=Path)
    parser.add_argument("--latitude", default="lat")
    parser.add_argument("--longitude", default="lon")
    parser.add_argument("--mask", default="LANDMASK")
    parser.add_argument("--chunk-rows", type=int, default=128)
    parser.add_argument("--progress-interval", type=int, default=10)
    parser.add_argument("--mpi-ranks", type=int, default=16)
    return parser.parse_args()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def print_progress(completed_rows, total_rows, start_time):
    elapsed_seconds = time.monotonic() - start_time
    rows_per_second = completed_rows / elapsed_seconds
    remaining_seconds = (total_rows - completed_rows) / rows_per_second
    print(
        f"Validated {completed_rows:,}/{total_rows:,} latitude rows "
        f"({100.0 * completed_rows / total_rows:.1f}%), "
        f"elapsed {elapsed_seconds / 60.0:.1f} min, "
        f"ETA {remaining_seconds / 60.0:.1f} min",
        flush=True,
    )


def validate_schema(mesh):
    for dimension_name, expected_size in REQUIRED_DIMENSIONS.items():
        require(
            dimension_name in mesh.dimensions,
            f"Missing dimension {dimension_name!r}.",
        )
        actual_size = len(mesh.dimensions[dimension_name])
        require(
            actual_size == expected_size,
            f"Dimension {dimension_name!r} is {actual_size}; expected {expected_size}.",
        )

    for dimension_name in ("nodeCount", "elementCount"):
        require(
            dimension_name in mesh.dimensions,
            f"Missing dimension {dimension_name!r}.",
        )

    missing_variables = REQUIRED_VARIABLES - set(mesh.variables)
    require(
        not missing_variables,
        f"Missing required variables: {sorted(missing_variables)}.",
    )

    node_count = len(mesh.dimensions["nodeCount"])
    element_count = len(mesh.dimensions["elementCount"])
    expected_shapes = {
        "origGridDims": (2,),
        "nodeCoords": (node_count, 2),
        "elementConn": (element_count, 4),
        "numElementConn": (element_count,),
        "elementMask": (element_count,),
    }
    for variable_name, expected_shape in expected_shapes.items():
        actual_shape = mesh.variables[variable_name].shape
        require(
            actual_shape == expected_shape,
            f"Variable {variable_name!r} has shape {actual_shape}; "
            f"expected {expected_shape}.",
        )

    expected_dtypes = {
        "nodeCoords": np.dtype(np.float64),
        "elementConn": np.dtype(np.int32),
        "numElementConn": np.dtype(np.int8),
        "elementMask": np.dtype(np.int32),
    }
    for variable_name, expected_dtype in expected_dtypes.items():
        actual_dtype = mesh.variables[variable_name].dtype
        require(
            actual_dtype == expected_dtype,
            f"Variable {variable_name!r} has dtype {actual_dtype}; "
            f"expected {expected_dtype}.",
        )

    require(
        getattr(mesh, "generationComplete", 0) == 1,
        "Mesh is not marked with generationComplete=1.",
    )
    return node_count, element_count


def read_input_grid(args):
    if args.input_data is None:
        return None
    require(args.input_data.is_file(), f"Input data file does not exist: {args.input_data}")

    input_dataset = Dataset(args.input_data, mode="r")
    input_dataset.set_auto_maskandscale(False)
    try:
        latitudes = read_coordinate(input_dataset, args.latitude)
        longitudes = read_coordinate(input_dataset, args.longitude)
        require(
            args.mask in input_dataset.variables,
            f"Input data does not contain mask {args.mask!r}.",
        )
        mask_variable = input_dataset.variables[args.mask]
        expected_dimensions = (args.latitude, args.longitude)
        require(
            mask_variable.dimensions == expected_dimensions,
            f"Input mask dimensions are {mask_variable.dimensions}; "
            f"expected {expected_dimensions}.",
        )
        if mask_variable.chunking() != "contiguous":
            mask_variable.set_var_chunk_cache(
                size=256 * 2**20,
                nelems=1_000_003,
                preemption=0.75,
            )
        return input_dataset, latitudes, longitudes, mask_variable
    except Exception:
        input_dataset.close()
        raise


def validate_rectilinear_mesh(args, mesh, input_grid, node_count, element_count):
    original_grid_dimensions = np.asarray(
        mesh.variables["origGridDims"][:], dtype=np.int64
    )
    longitude_count = int(original_grid_dimensions[0])
    latitude_count = int(original_grid_dimensions[1])

    require(longitude_count >= 2, "Longitude count must be at least two.")
    require(latitude_count >= 2, "Latitude count must be at least two.")
    require(
        element_count == latitude_count * longitude_count,
        "elementCount does not equal latitude_count * longitude_count.",
    )
    require(
        node_count == (latitude_count + 1) * longitude_count,
        "nodeCount does not equal (latitude_count + 1) * longitude_count.",
    )

    if input_grid is None:
        longitude_nodes = np.asarray(
            mesh.variables["nodeCoords"][:longitude_count, 0], dtype=np.float64
        )
        latitude_edges = np.asarray(
            mesh.variables["nodeCoords"][::longitude_count, 1], dtype=np.float64
        )
        longitudes = None
        latitudes = None
        mask_variable = None
    else:
        _, latitudes, longitudes, mask_variable = input_grid
        require(
            longitude_count == longitudes.size,
            f"Mesh has {longitude_count} longitudes but input has {longitudes.size}.",
        )
        require(
            latitude_count == latitudes.size,
            f"Mesh has {latitude_count} latitudes but input has {latitudes.size}.",
        )
        longitude_edges = calculate_longitude_edges(longitudes)
        longitude_nodes = np.mod(longitude_edges[:-1], 360.0)
        longitude_nodes[
            np.isclose(longitude_nodes, 360.0, rtol=0.0, atol=COORDINATE_ATOL)
        ] = 0.0
        latitude_edges = calculate_latitude_edges(latitudes)

    node_coordinates = mesh.variables["nodeCoords"]
    connectivity = mesh.variables["elementConn"]
    connection_counts = mesh.variables["numElementConn"]
    element_masks = mesh.variables["elementMask"]
    center_coordinates = mesh.variables.get("centerCoords")
    longitude_indices = np.arange(longitude_count, dtype=np.int64)
    east_indices = np.roll(longitude_indices, -1)
    start_time = time.monotonic()
    global_connectivity_minimum = node_count
    global_connectivity_maximum = 0

    for chunk_number, row_start in enumerate(
        range(0, latitude_count, args.chunk_rows), start=1
    ):
        row_stop = min(row_start + args.chunk_rows, latitude_count)
        row_count = row_stop - row_start
        element_start = row_start * longitude_count
        element_stop = row_stop * longitude_count
        node_stop_row = row_stop
        if row_stop == latitude_count:
            node_stop_row += 1
        node_start = row_start * longitude_count
        node_stop = node_stop_row * longitude_count

        node_values = np.asarray(node_coordinates[node_start:node_stop, :])
        require(
            np.all(np.isfinite(node_values)),
            f"nodeCoords contains non-finite values in node rows "
            f"{row_start}:{node_stop_row}.",
        )
        node_values = node_values.reshape(-1, longitude_count, 2)
        require(
            np.allclose(
                node_values[:, :, 0],
                longitude_nodes[None, :],
                rtol=0.0,
                atol=COORDINATE_ATOL,
            ),
            f"Node longitudes do not match the rectilinear layout in rows "
            f"{row_start}:{node_stop_row}.",
        )
        require(
            np.allclose(
                node_values[:, :, 1],
                latitude_edges[row_start:node_stop_row, None],
                rtol=0.0,
                atol=COORDINATE_ATOL,
            ),
            f"Node latitudes do not match the expected edges in rows "
            f"{row_start}:{node_stop_row}.",
        )

        connectivity_values = np.asarray(
            connectivity[element_start:element_stop, :], dtype=np.int64
        ).reshape(row_count, longitude_count, 4)
        block_minimum = int(connectivity_values.min())
        block_maximum = int(connectivity_values.max())
        require(
            block_minimum >= 1 and block_maximum <= node_count,
            f"Connectivity is outside [1, {node_count}] in latitude rows "
            f"{row_start}:{row_stop}: [{block_minimum}, {block_maximum}].",
        )
        global_connectivity_minimum = min(
            global_connectivity_minimum, block_minimum
        )
        global_connectivity_maximum = max(
            global_connectivity_maximum, block_maximum
        )

        south_offsets = (
            np.arange(row_start, row_stop, dtype=np.int64)[:, None]
            * longitude_count
        )
        north_offsets = south_offsets + longitude_count
        expected_connectivity = (
            south_offsets + longitude_indices[None, :] + 1,
            south_offsets + east_indices[None, :] + 1,
            north_offsets + east_indices[None, :] + 1,
            north_offsets + longitude_indices[None, :] + 1,
        )
        for corner_index, expected_corner in enumerate(expected_connectivity):
            require(
                np.array_equal(
                    connectivity_values[:, :, corner_index], expected_corner
                ),
                f"Connectivity corner {corner_index + 1} does not match the "
                f"rectilinear periodic topology in rows {row_start}:{row_stop}.",
            )

        connection_count_values = np.asarray(
            connection_counts[element_start:element_stop]
        )
        require(
            np.all(connection_count_values == 4),
            f"numElementConn contains values other than 4 in rows "
            f"{row_start}:{row_stop}.",
        )

        mesh_mask_values = np.asarray(
            element_masks[element_start:element_stop], dtype=np.int32
        )
        require(
            np.all((mesh_mask_values == 0) | (mesh_mask_values == 1)),
            f"elementMask contains values other than 0 and 1 in rows "
            f"{row_start}:{row_stop}.",
        )
        if mask_variable is not None:
            input_mask_values = np.asarray(mask_variable[row_start:row_stop, :])
            require(
                np.all(np.isfinite(input_mask_values)),
                f"Input mask contains non-finite values in rows "
                f"{row_start}:{row_stop}.",
            )
            require(
                input_mask_values.min() >= 0 and input_mask_values.max() <= 1,
                f"Input mask is outside [0, 1] in rows {row_start}:{row_stop}.",
            )
            expected_mask = (input_mask_values > 0).astype(np.int32).reshape(-1)
            require(
                np.array_equal(mesh_mask_values, expected_mask),
                f"elementMask does not match input mask > 0 in rows "
                f"{row_start}:{row_stop}.",
            )

        if center_coordinates is not None:
            center_values = np.asarray(
                center_coordinates[element_start:element_stop, :]
            ).reshape(row_count, longitude_count, 2)
            require(
                np.all(np.isfinite(center_values)),
                f"centerCoords contains non-finite values in rows "
                f"{row_start}:{row_stop}.",
            )
            if longitudes is not None and latitudes is not None:
                require(
                    np.allclose(
                        center_values[:, :, 0],
                        longitudes[None, :],
                        rtol=0.0,
                        atol=COORDINATE_ATOL,
                    ),
                    f"Center longitudes do not match input in rows "
                    f"{row_start}:{row_stop}.",
                )
                require(
                    np.allclose(
                        center_values[:, :, 1],
                        latitudes[row_start:row_stop, None],
                        rtol=0.0,
                        atol=COORDINATE_ATOL,
                    ),
                    f"Center latitudes do not match input in rows "
                    f"{row_start}:{row_stop}.",
                )

        if chunk_number % args.progress_interval == 0 or row_stop == latitude_count:
            print_progress(row_stop, latitude_count, start_time)

    require(
        global_connectivity_minimum == 1,
        f"Global connectivity minimum is {global_connectivity_minimum}; expected 1.",
    )
    require(
        global_connectivity_maximum == node_count,
        f"Global connectivity maximum is {global_connectivity_maximum}; "
        f"expected {node_count}.",
    )
    return longitude_count, latitude_count


def report_int32_reader_limit(element_count, nodes_per_element, mpi_ranks):
    connectivity_entry_count = element_count * nodes_per_element
    print(f"Connectivity entries: {connectivity_entry_count:,}")
    print(f"Signed 32-bit maximum: {INT32_MAX:,}")
    if connectivity_entry_count <= INT32_MAX:
        print("ESMF 32-bit connectivity-index compatibility check: PASS")
        return

    first_crossing_element = INT32_MAX // nodes_per_element
    affected_ranks = []
    for rank in range(mpi_ranks):
        element_start = element_count * rank // mpi_ranks
        element_stop = element_count * (rank + 1) // mpi_ranks
        if element_stop * nodes_per_element > INT32_MAX:
            affected_ranks.append(rank)

    print("ESMF 32-bit connectivity-index compatibility check: WARNING")
    print(
        f"The flattened connectivity exceeds INT32_MAX beginning near element "
        f"{first_crossing_element:,}."
    )
    print(
        f"With {mpi_ranks} equal contiguous element partitions, affected PETs are "
        f"{affected_ranks}."
    )
    print(
        "If these PET numbers match ESMF 'node ids must be >= 1' logs, the mesh "
        "values are valid but the ESMF parallel file reader is overflowing a "
        "signed 32-bit flattened-connectivity index."
    )


def check_mesh(args):
    require(args.mesh.is_file(), f"Mesh file does not exist: {args.mesh}")
    require(args.chunk_rows > 0, "--chunk-rows must be positive.")
    require(args.progress_interval > 0, "--progress-interval must be positive.")
    require(args.mpi_ranks > 0, "--mpi-ranks must be positive.")

    input_grid = read_input_grid(args)
    try:
        with Dataset(args.mesh, mode="r") as mesh:
            mesh.set_auto_maskandscale(False)
            print(f"Mesh: {args.mesh}")
            print(f"Format: {mesh.data_model}")
            if args.input_data is not None:
                print(f"Input data: {args.input_data}")
            node_count, element_count = validate_schema(mesh)
            longitude_count, latitude_count = validate_rectilinear_mesh(
                args,
                mesh,
                input_grid,
                node_count,
                element_count,
            )
            print("Structural validation: PASS")
            print(
                f"Grid: {longitude_count:,} longitudes x "
                f"{latitude_count:,} latitudes"
            )
            print(f"Nodes: {node_count:,}")
            print(f"Elements: {element_count:,}")
            report_int32_reader_limit(element_count, 4, args.mpi_ranks)
    finally:
        if input_grid is not None:
            input_grid[0].close()


def main():
    check_mesh(parse_args())


if __name__ == "__main__":
    main()
# [YC DEV03 END]
