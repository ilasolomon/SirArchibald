# Tools

## attach_fur_to_body.py : animated fur for the shot

The groom in `assets/sirArchibald/crv/fur.usd` is static: it sits on the body's
rest pose. This script attaches every curve to the animated body in `stage.usd`
and writes the result as animated USD BasisCurves, so the fur moves with Sir
Archibald through the shot.

Each curve is pinned at its root to the closest point of the rest body and then
moved rigidly with the skin there (position, normal and surface direction),
frame by frame. Curve shapes, widths and primvars stay as authored; only the
points, normals and bounds are animated.

The baked frames are about 7 GB, too big for GitHub, so they are not in the
repo (`.gitignore` skips them). Run this script once after cloning to make them.

### 1. Install

You need Python 3 (tested with 3.12). Make a virtual environment and install
three packages from PyPI:

```bash
cd SirArchibald
python3 -m venv .venv
.venv/bin/pip install usd-core numpy scipy
```

(Any Python that already has USD's `pxr` module, numpy and scipy works too,
for example the Python of your DCC.)

### 2. Run

```bash
.venv/bin/python tools/attach_fur_to_body.py
```

With no arguments it reads this repo's files and bakes every frame the body has
(1000 to 1289). It prints its progress. On a 32-thread desktop it took about
1.5 minutes and up to 1.4 GB of memory. Check you have about 7 GB of free disk first.

To try it on a few frames first, write them somewhere else so the full bake is
not mixed with them:

```bash
.venv/bin/python tools/attach_fur_to_body.py --outdir /tmp/furtest --start 1199 --end 1201
```

### 3. What it writes

All in `cfx/`:

| File | What it is |
|---|---|
| `sirArchibald01_fur.usd` | The layer to load: the curves, their widths and primvars, and the links to the clips. In git. |
| `sirArchibald01_fur.manifest.usda` | A list of the attributes the clips animate. In git. |
| `sirArchibald01_fur_clips/*.usd` | The baked frames, 30 per file (USD value clips). Not in git. |

`sirArchibald01_fur.usd` without its clips folder loads, but the fur stays in
the rest pose and does not follow the body.

The layer keeps the groom's two purposes: `crv/render/` (201,387 fur and 218
mustache curves) and `crv/proxy/` (1,976 + 2 curves). Viewers often show only
the proxy fur by default; turn on the render purpose to see the full fur.

### 4. Put the fur in the shot

The layer's root prim matches the asset's root, so reference it onto the
character prim, on top of the asset. In a layer next to `stage.usd`:

```usda
#usda 1.0
(
    subLayers = [
        @./stage.usd@
    ]
)

over "sirArchibald01" (
    prepend references = @./cfx/sirArchibald01_fur.usd@
)
{
}
```

The fur then appears at `/sirArchibald01/crv/render/fur` (and
`.../proxy/fur_pxy`), on the moving body. `stage.usd` itself is not changed.

### Options

`--help` lists them all.

| Option | Default | Meaning |
|---|---|---|
| `--stage` | `stage.usd` | Shot with the animated body |
| `--asset` | `assets/sirArchibald/assembly.usd` | Asset with the rest body the groom was made on |
| `--fur` | `assets/sirArchibald/crv/fur.usd` | The static groom |
| `--outdir` | `cfx` | Where to write |
| `--name` | `sirArchibald01_fur` | Base name of the files written |
| `--start`, `--end` | the body's first and last frame | Frames to bake |
| `--chunk` | `30` | Frames per clip file |

### If you change the groom

The script assumes the groom sits on the asset's rest body
(`/__root/geo/sirArchibald/body_grp/body` in `assembly.usd`), not on frame 1001
of the shot. It prints how far the curve roots are from that body. The median
should be close to 0. If it isn't, the groom was made on a different pose, and
the fur will not stay on the skin.
