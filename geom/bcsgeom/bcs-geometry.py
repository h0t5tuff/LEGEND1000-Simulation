#!/usr/bin/env python
"""The BACoN calibration source (BCS) for LEGEND.app's bcs viewer: the CAD meshes of BACONCalibrationSimulation
(copied here from its STLFiles/), placed at the CAD origin as its DetectorConstruction.cc places them, with the
same interface as the autopeels (LAYERS, load_geometry, read_colours, assemble), so app/make_app.py exports it
the same way. The LAr cylinder (radius 50 cm, length 100 cm) is left out: it would hide the source.
The two filters (bacon2Data: chan 0 polycarbonate, chan 8 glass) are their own STLs, not from the CAD: 6 x 6 x 1 mm
boxes on the source-facing side of the -90 deg (x = 0, y < 0) SiPM tile at 31 cm (polycarbonate) and 11 cm (glass),
tilted with the tile.
"""

import re
from pathlib import Path

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData
from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper

HERE = Path(__file__).resolve().parent
DWELL = 3.0  # s per layer at start
FADE = 0.5  # s a layer takes to fade out or back in
START_THETA_PHI = (70, 20)  # deg, z up

# volume: (STL file [mm], colour of the simulation's vis attributes, hierarchy depth: the windows win the 14 nm overlap)
PARTS = {
    "SourceHousing": ("compact_source_assembly_copper_coarsemesh_v20260609.STL", (184 / 255, 115 / 255, 51 / 255, 1.0), 1),
    "AlPlate": ("compact_source_assembly_foil_coarsemesh_v20260609.STL", (163 / 255, 167 / 255, 169 / 255, 1.0), 1),
    "SiPMWindows": ("compact_source_assembly_windows_coarsemesh_v20260609.STL", (0.15, 0.35, 1.0, 1.0), 2),
    "PolycarbonateFilter": ("compact_source_assembly_polycarbonate_filter_v20260609.STL", (0.95, 0.75, 0.2, 1.0), 2),
    "GlassFilter": ("compact_source_assembly_glass_filter_v20260609.STL", (0.6, 0.9, 0.85, 1.0), 2),
}
# peel order, outside in; whatever no layer matches (the SiPM windows) is the core
LAYERS = [
    ("Cu source housing", r"SourceHousing"),
    ("Al plate", r"AlPlate"),
    ("polycarbonate filter", r"PolycarbonateFilter"),
    ("glass filter", r"GlassFilter"),
]


def _points(a):
    pts = vtkPoints()
    pts.SetData(numpy_to_vtk(np.ascontiguousarray(a, dtype=np.float32), deep=True))
    return pts


def _surface(stl: Path):
    """An STL -> merged points, smooth normals (split at edges sharper than 30 deg), triangles."""
    from vtkmodules.vtkFiltersCore import vtkCleanPolyData, vtkPolyDataNormals
    from vtkmodules.vtkIOGeometry import vtkSTLReader

    r = vtkSTLReader()
    r.SetFileName(str(stl))
    clean = vtkCleanPolyData()
    clean.SetInputConnection(r.GetOutputPort())
    nrm = vtkPolyDataNormals()
    nrm.SetInputConnection(clean.GetOutputPort())
    nrm.SetFeatureAngle(30)
    nrm.SplittingOn()
    nrm.ConsistencyOff()  # keep the CAD winding (outward)
    nrm.ComputeCellNormalsOff()
    nrm.Update()
    out = nrm.GetOutput()
    return (vtk_to_numpy(out.GetPoints().GetData()).astype(np.float32),
            vtk_to_numpy(out.GetPointData().GetNormals()).astype(np.float32),
            vtk_to_numpy(out.GetPolys().GetConnectivityArray()).reshape(-1, 3).astype(np.int32))


def load_geometry():
    """The autopeels' geometry dict: one surface per volume, each placed once without rotation or shift."""
    surf = [_surface(HERE / f) for f, _, _ in PARTS.values()]
    g = {"names": np.array(list(PARTS)), "depth": np.array([d for _, _, d in PARTS.values()]),
         "pts": np.concatenate([s[0] for s in surf]), "nrm": np.concatenate([s[1] for s in surf]),
         "tri": np.concatenate([s[2] for s in surf]), "rot": np.tile(np.eye(3), (len(PARTS), 1, 1)),
         "tra": np.zeros((len(PARTS), 3)), "n_pts": np.array([len(s[0]) for s in surf]),
         "n_tri": np.array([len(s[2]) for s in surf]), "n_pl": np.ones(len(PARTS), dtype=int)}
    for k in ("pts", "tri", "pl"):
        g[f"o_{k}"] = np.concatenate([[0], np.cumsum(g[f"n_{k}"])])
    return g


def read_colours():
    return {name: rgba for name, (_, rgba, _) in PARTS.items()}


def make_actor(p, n, t, rgba):
    pd = vtkPolyData()
    pd.SetPoints(_points(p))
    cells = vtkCellArray()
    cells.SetData(3, numpy_to_vtkIdTypeArray(t.astype(np.int64).ravel(), deep=True))
    pd.SetPolys(cells)
    normals = numpy_to_vtk(np.ascontiguousarray(n, dtype=np.float32), deep=True)
    normals.SetName("Normals")
    pd.GetPointData().SetNormals(normals)
    mapper = vtkPolyDataMapper()
    mapper.SetInputData(pd)
    mapper.ScalarVisibilityOff()
    actor = vtkActor()
    actor.SetMapper(mapper)
    actor.GetProperty().SetColor(*rgba[:3])
    return actor


def assemble(g, colours):
    """(layers, triangles) as the autopeels return them; the core (the SiPM windows) is the last layer."""
    names = [str(n) for n in g["names"]]
    regexes = [re.compile(rx) for _, rx in LAYERS]
    layers = [{"label": lab, "actors": [], "lvs": 0, "placements": 0} for lab, _ in LAYERS]
    layers.append({"label": "SiPM windows", "actors": [], "lvs": 0, "placements": 0})
    for i, name in enumerate(names):
        j = next((j for j, rx in enumerate(regexes) if rx.fullmatch(name)), len(LAYERS))
        a, b = g["o_pts"][i], g["o_pts"][i + 1]
        t = g["tri"][g["o_tri"][i]:g["o_tri"][i + 1]]
        layers[j]["actors"].append((make_actor(g["pts"][a:b], g["nrm"][a:b], t, colours[name]), colours[name][3]))
        layers[j]["lvs"] += 1
        layers[j]["placements"] += 1
    return layers, int(g["n_tri"].sum())


if __name__ == "__main__":
    for lay in assemble(load_geometry(), read_colours())[0]:
        print(lay["label"])
