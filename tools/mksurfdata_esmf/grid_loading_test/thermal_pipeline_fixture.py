# [YC DEV05 BEGIN] Tiny spatially varying fixture and independent output oracle
import os
import sys

import numpy as np
from netCDF4 import Dataset

names = ("TK_ROOF", "TK_WALL", "CV_ROOF", "CV_WALL", "CV_IMPROAD", "TK_IMPROAD")
nx, ny, nz = 8, 4, 10
cells = np.arange(nx * ny).reshape(ny, nx)
thermal = 10 * np.arange(1, nz + 1)[:, None, None] + cells[None, :, :]
fixture_case = os.environ.get("THERMAL_FIXTURE_CASE", "finite")
assert fixture_case in ("finite", "inactive_nan", "zero_facet_nan", "active_roof_nan", "active_thermal_nan")

if sys.argv[1:] == ["check"]:
    with Dataset("thermal_source.nc") as source:
        fixture_case = source.fixture_case
    assert fixture_case in ("finite", "inactive_nan", "zero_facet_nan"), "Invalid active input must not produce successful output"
    with Dataset("thermal_pipeline.nc") as output:
        output.set_auto_mask(False)
        assert output.data_model == "NETCDF3_64BIT_DATA"
        for v, name in enumerate(names, 1):
            variable = output[name]
            assert variable.dimensions == ("nlevurb", "numurbl", "lat", "lon")
            expected = np.repeat((1000 * v + thermal)[:, None, :, :], 3, axis=1)
            expected[:, :, 0, :] = 0
            if fixture_case == "inactive_nan":
                expected[:, :, 1, 0] = 0
            elif fixture_case == "zero_facet_nan":
                column = 0 if "ROOF" in name else 1 if "WALL" in name else 2
                expected[:, :, 1, column] = 0
            np.testing.assert_allclose(variable[:], expected, rtol=1e-10, atol=1e-8)
    print("PASS: independent spatial, level, variable and density-class output checks")
    sys.exit(0)

assert not sys.argv[1:]
lon_edges = np.linspace(0, 360, nx + 1)
lat_edges = np.linspace(-60, 60, ny + 1)
lon = (lon_edges[1:] + lon_edges[:-1]) / 2
lat = (lat_edges[1:] + lat_edges[:-1]) / 2
x, y = np.meshgrid(lon, lat)
corner_lon = np.array([[lon_edges[i], lon_edges[i+1], lon_edges[i+1], lon_edges[i]]
                       for j in range(ny) for i in range(nx)])
corner_lat = np.array([[lat_edges[j], lat_edges[j], lat_edges[j+1], lat_edges[j+1]]
                       for j in range(ny) for i in range(nx)])

with Dataset("thermal_source.nc", "w", clobber=False, format="NETCDF3_64BIT_DATA") as source:
    source.fixture_case = fixture_case
    for name, length in (("lon", nx), ("lat", ny), ("nlevurb", nz)):
        source.createDimension(name, length)
    source.createVariable("lon", "f8", ("lon",))[:] = lon
    source.createVariable("lat", "f8", ("lat",))[:] = lat
    fields = {"LANDMASK": np.ones((ny, nx)), "PCT_URBAN": 20 + cells,
              "WTLUNIT_ROOF": 0.2 + cells / 100, "WTROAD_PERV": 0.1 + cells / 200,
              "CANYON_HWR": 0.5 + cells / 20}
    fields["LANDMASK"][0, :] = 0
    if fixture_case == "inactive_nan":
        fields["PCT_URBAN"][1, 0] = 0
        for name in ("WTLUNIT_ROOF", "WTROAD_PERV", "CANYON_HWR"):
            fields[name][0, :] = np.nan
            fields[name][1, 0] = np.nan
    elif fixture_case == "active_roof_nan":
        fields["WTLUNIT_ROOF"][1, 1] = np.nan
    elif fixture_case == "zero_facet_nan":
        fields["WTLUNIT_ROOF"][1, 0] = 0
        fields["CANYON_HWR"][1, 1] = 0
        fields["WTROAD_PERV"][1, 2] = 1
    for name, values in fields.items():
        source.createVariable(name, "f4", ("lat", "lon"), fill_value=np.nan)[:] = values
    for v, name in enumerate(names, 1):
        values = (1000*v + thermal).astype("f4")
        if fixture_case == "inactive_nan":
            values[:, 0, :] = np.nan
            values[:, 1, 0] = np.nan
        elif fixture_case == "active_thermal_nan" and name == "TK_ROOF":
            values[4, 1, 1] = np.nan
        elif fixture_case == "zero_facet_nan":
            column = 0 if "ROOF" in name else 1 if "WALL" in name else 2
            values[:, 1, column] = np.nan
        source.createVariable(name, "f4", ("nlevurb", "lat", "lon"), fill_value=np.nan)[:] = values

with Dataset("thermal_scrip.nc", "w", clobber=False, format="NETCDF3_64BIT_OFFSET") as scrip:
    for name, length in (("grid_size", nx*ny), ("grid_corners", 4), ("grid_rank", 2)):
        scrip.createDimension(name, length)
    scrip.createVariable("grid_dims", "i4", ("grid_rank",))[:] = [nx, ny]
    scrip.createVariable("grid_imask", "i4", ("grid_size",))[:] = 1
    for name, values in (("grid_center_lon", x.ravel()), ("grid_center_lat", y.ravel()),
                         ("grid_corner_lon", corner_lon), ("grid_corner_lat", corner_lat)):
        dims = ("grid_size", "grid_corners") if values.ndim == 2 else ("grid_size",)
        variable = scrip.createVariable(name, "f8", dims)
        variable.units = "degrees"
        variable[:] = values

with Dataset("thermal_mesh.nc", "w", clobber=False, format="NETCDF3_64BIT_OFFSET") as mesh:
    for name, length in (("nodeCount", nx*ny*4), ("elementCount", nx*ny),
                         ("maxNodePElement", 4), ("coordDim", 2)):
        mesh.createDimension(name, length)
    nodes = mesh.createVariable("nodeCoords", "f8", ("nodeCount", "coordDim"))
    nodes.units = "degrees"
    nodes[:] = np.column_stack((corner_lon.ravel(), corner_lat.ravel()))
    conn = mesh.createVariable("elementConn", "i4", ("elementCount", "maxNodePElement"))
    conn.start_index = 1
    conn[:] = np.arange(1, nx*ny*4+1).reshape(-1, 4)
    mesh.createVariable("numElementConn", "i4", ("elementCount",))[:] = 4
    centers = mesh.createVariable("centerCoords", "f8", ("elementCount", "coordDim"))
    centers.units = "degrees"
    centers[:] = np.column_stack((x.ravel(), y.ravel()))
print(f"Created tiny thermal fixture: {fixture_case}")
# [YC DEV05 END]
