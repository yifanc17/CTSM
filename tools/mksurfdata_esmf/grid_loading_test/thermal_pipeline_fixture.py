# [YC DEV05 BEGIN] Tiny spatially varying fixture and independent output oracle
import sys

import numpy as np
from netCDF4 import Dataset

names = ("TK_ROOF", "TK_WALL", "CV_ROOF", "CV_WALL", "CV_IMPROAD", "TK_IMPROAD")
nx, ny, nz = 8, 4, 10
cells = np.arange(nx * ny).reshape(ny, nx)
thermal = 10 * np.arange(1, nz + 1)[:, None, None] + cells[None, :, :]

if sys.argv[1:] == ["check"]:
    with Dataset("thermal_pipeline.nc") as output:
        output.set_auto_mask(False)
        assert output.data_model == "NETCDF3_64BIT_DATA"
        for v, name in enumerate(names, 1):
            variable = output[name]
            assert variable.dimensions == ("nlevurb", "numurbl", "lat", "lon")
            expected = np.repeat((1000 * v + thermal)[:, None, :, :], 3, axis=1)
            expected[:, :, 0, :] = 0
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
    for name, length in (("lon", nx), ("lat", ny), ("nlevurb", nz)):
        source.createDimension(name, length)
    source.createVariable("lon", "f8", ("lon",))[:] = lon
    source.createVariable("lat", "f8", ("lat",))[:] = lat
    fields = {"LANDMASK": np.ones((ny, nx)), "PCT_URBAN": 20 + cells,
              "WTLUNIT_ROOF": 0.2 + cells / 100, "WTROAD_PERV": 0.1 + cells / 200,
              "CANYON_HWR": 0.5 + cells / 20}
    fields["LANDMASK"][0, :] = 0
    for name, values in fields.items():
        source.createVariable(name, "f4", ("lat", "lon"), fill_value=np.nan)[:] = values
    for v, name in enumerate(names, 1):
        source.createVariable(name, "f4", ("nlevurb", "lat", "lon"), fill_value=np.nan)[:] = 1000*v + thermal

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
print("Created tiny thermal inputs; expected output retains each active source cell's profile.")
# [YC DEV05 END]
