"""
GradientChip - Fusion script: Christmas-tree microfluidic gradient generator.

Draws the channel footprint on the XY plane and extrudes it to channel depth,
giving ONE solid body = the fluid domain (the shape Autodesk CFD needs).

Layout (all lengths in mm unless noted):
  node(s, j) = ( s*DX , (j - (s+1)/2) * PITCH )      s = 0..STAGES, j = 0..s+1
  every node at stage s < STAGES feeds node(s+1, j) and node(s+1, j+1)
  inlet stubs end on the two stage-0 nodes, outlet stubs start on the last stage

Edit the parameters below and re-run to regenerate (delete the old body first).
"""
import math

try:
    import adsk.core
    import adsk.fusion
    import traceback
except ImportError:          # lets the geometry code be tested outside Fusion
    adsk = None

# ------------------------- design parameters -------------------------
STAGES = 3                            # -> STAGES + 2 = 5 outlets
DX_MM = 1.2                           # spacing between stages (x)
PITCH_MM = 1.0                        # spacing between nodes in a stage (y)
DEPTH_UM = 100.0                      # channel depth, same everywhere
WIDTH_UM = [80.000, 130.599, 165.265] # diagonal channel width, stage 1, 2, 3
W_IO_UM = 100.0                       # inlet / outlet stub width
STUB_MM = 0.5                         # inlet / outlet stub length
# ---------------------------------------------------------------------


def node(s, j):
    return (s * DX_MM, (j - (s + 1) / 2.0) * PITCH_MM)


def build_shapes():
    """Return (rects, circles) in mm. rect = (start, end, width_mm),
    circle = (center, radius_mm)."""
    assert len(WIDTH_UM) == STAGES, "WIDTH_UM needs one entry per stage"
    w = [x / 1000.0 for x in WIDTH_UM]
    w_io = W_IO_UM / 1000.0
    rects = []
    for s in range(STAGES):                       # diagonal channels
        for j in range(s + 2):
            for t in (j, j + 1):
                rects.append((node(s, j), node(s + 1, t), w[s]))
    for j in (0, 1):                              # inlet stubs
        n = node(0, j)
        rects.append(((n[0] - STUB_MM, n[1]), n, w_io))
    for j in range(STAGES + 2):                   # outlet stubs
        n = node(STAGES, j)
        rects.append((n, (n[0] + STUB_MM, n[1]), w_io))
    circles = []                                  # round every junction
    for s in range(STAGES + 1):
        for j in range(s + 2):
            widths = []
            if s > 0:
                widths.append(w[s - 1])
            if s < STAGES:
                widths.append(w[s])
            if s == 0 or s == STAGES:
                widths.append(w_io)
            circles.append((node(s, j), max(widths) / 2.0))
    return rects, circles


def rect_corners(start, end, width):
    dx, dy = end[0] - start[0], end[1] - start[1]
    length = math.hypot(dx, dy)
    ux, uy = dx / length, dy / length
    nx, ny = -uy * width / 2.0, ux * width / 2.0
    return [(start[0] + nx, start[1] + ny), (end[0] + nx, end[1] + ny),
            (end[0] - nx, end[1] - ny), (start[0] - nx, start[1] - ny)]


def point_in_channels(x, y, rects, circles, eps=1e-9):
    for (sx, sy), (ex, ey), w in rects:
        dx, dy = ex - sx, ey - sy
        length = math.hypot(dx, dy)
        ux, uy = dx / length, dy / length
        t = (x - sx) * ux + (y - sy) * uy
        d = -(x - sx) * uy + (y - sy) * ux
        if -eps <= t <= length + eps and abs(d) <= w / 2.0 + eps:
            return True
    for (cx, cy), r in circles:
        if math.hypot(x - cx, y - cy) <= r + eps:
            return True
    return False


def run(context):
    ui = None
    try:
        app = adsk.core.Application.get()
        ui = app.userInterface
        design = adsk.fusion.Design.cast(app.activeProduct)
        if design is None:
            ui.messageBox("Open a Design document first (File > New Design).")
            return
        root = design.rootComponent
        mm = 0.1            # Fusion API lengths are centimetres

        rects, circles = build_shapes()
        sketch = root.sketches.add(root.xYConstructionPlane)
        sketch.name = "gradient_footprint"
        lines = sketch.sketchCurves.sketchLines
        for start, end, width in rects:
            c = [adsk.core.Point3D.create(x * mm, y * mm, 0)
                 for x, y in rect_corners(start, end, width)]
            l1 = lines.addByTwoPoints(c[0], c[1])
            l2 = lines.addByTwoPoints(l1.endSketchPoint, c[2])
            l3 = lines.addByTwoPoints(l2.endSketchPoint, c[3])
            lines.addByTwoPoints(l3.endSketchPoint, l1.startSketchPoint)
        for (cx, cy), r in circles:
            sketch.sketchCurves.sketchCircles.addByCenterRadius(
                adsk.core.Point3D.create(cx * mm, cy * mm, 0), r * mm)

        # keep only profiles that lie inside a channel (drops the empty
        # regions enclosed between channels)
        keep = adsk.core.ObjectCollection.create()
        dropped = 0
        for prof in sketch.profiles:
            c = prof.areaProperties(
                adsk.fusion.CalculationAccuracy.LowCalculationAccuracy).centroid
            if point_in_channels(c.x / mm, c.y / mm, rects, circles):
                keep.add(prof)
            else:
                dropped += 1

        ext_in = root.features.extrudeFeatures.createInput(
            keep, adsk.fusion.FeatureOperations.NewBodyFeatureOperation)
        ext_in.setDistanceExtent(
            False, adsk.core.ValueInput.createByReal(DEPTH_UM * 1e-4))
        ext = root.features.extrudeFeatures.add(ext_in)
        body = ext.bodies.item(0)
        body.name = "fluid_domain"
        vol_mm3 = body.volume * 1000.0     # cm^3 -> mm^3
        ui.messageBox(
            "Done.\nProfiles extruded: %d (dropped %d enclosed gaps)\n"
            "Bodies created: %d\nFluid volume: %.3f mm^3"
            % (keep.count, dropped, ext.bodies.count, vol_mm3))
    except Exception:
        if ui:
            ui.messageBox("Failed:\n{}".format(traceback.format_exc()))
