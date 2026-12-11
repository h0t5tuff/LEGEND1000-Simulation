# app

`/Applications/LEGEND.app` opens with four viewers to choose from:

- **l200**: the LEGEND-200 geometry, peeled layer by layer as you rotate it
- **l1000**: the same for LEGEND-1000
- **rt**: the re-entrance tube designs: two sliders move the seams, and the 3D tube takes the colour of that
  design's background index
- **bcs**: the BACoN calibration source (Cu housing, Al plate, polycarbonate and glass filters, SiPM windows; CAD
  meshes in `geom/bcsgeom/`), peeled the same way

```bash
~/venvs/v/bin/python app/make_app.py
```

builds it, installs it and keeps `output/LEGEND.zip` to share (~30 s). Rebuild after a GDML or `output/designs.json`
changes.

| file             |                                         |
| ---------------- | --------------------------------------- |
| `make_app.py`    | the build                               |
| `legend.swift`   | the choices, and what the viewers share |
| `autopeel.swift` | l200, l1000 and bcs                     |
| `rt.swift`       | rt                                      |

Share the zip within LEGEND only (l200's geometry is private). A downloaded copy opens after one "Open Anyway"
in System Settings → Privacy & Security.
