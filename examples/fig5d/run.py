"""Generate synthetic tissue, run the CUDA ABM, and assemble a Figure 5D analogue."""
import argparse
import json
import math
import os
from pathlib import Path
import random
import subprocess


def make_inputs(config):
    w, h = config["grid"]["W"], config["grid"]["H"]
    rng = random.Random(config["seed"])
    rows = {key: ["x,y\n"] for key in ("boundary", "producers", "cancer", "normal")}
    vectors = ["x,y,vx,vy\n"]
    for y in range(h):
        for x in range(w):
            u, v = x / w, y / h
            # Curved tissue edge and a diagonal white-matter tract.
            edge = 0.08 + 1.2 * (v - 0.48)**2 + 0.025 * math.sin(14*v)
            if u < edge:
                continue
            if u < edge + 2/w:
                kind = "boundary"
            elif (u - 0.78)**2 + (v - 0.12)**2 < 0.008**2:
                kind = "cancer"
            elif rng.random() < 0.045:
                kind = "producers"
            elif rng.random() < 0.82:
                kind = "normal"
            else:
                kind = None
            if kind:
                rows[kind].append(f"{x},{y}\n")
            if u + 0.6*v > 0.72:
                vectors.append(f"{x},{y},-0.8,0.6\n")
    Path("inputs").mkdir(exist_ok=True)
    for name, lines in rows.items():
        Path(f"inputs/{name}.csv").write_text("".join(lines))
    Path("inputs/alignment.csv").write_text("".join(vectors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--simulate-only", action="store_true", help="skip PNG assembly")
    mode.add_argument("--plot-only", action="store_true", help="reuse existing snapshots")
    args = parser.parse_args()
    os.chdir(Path(__file__).resolve().parent)
    config = json.loads(Path("params.json").read_text())
    every = config["output"]["every"]
    times = list(range(every, config["steps"], every))
    if len(times) != 4:
        raise ValueError("Choose steps and output.every for four snapshots after t=0")
    out = Path(config["output"]["out_dir"])
    w, h = config["grid"]["W"], config["grid"]["H"]
    if not args.plot_only:
        make_inputs(config)
        os.environ.setdefault("OMP_NUM_THREADS", "4")
        subprocess.run(["./fig5d", "params.json"], check=True)
    if not args.simulate_only:
        assemble(out, w, h, times)


def assemble(out, w, h, times):
    from PIL import Image, ImageDraw

    panel = Image.new("RGB", (80 + 4*(w+4), 24 + 2*(h+4)), "white")
    draw = ImageDraw.Draw(panel)
    for col, t in enumerate(times):
        left = 80 + col*(w+4)
        draw.text((left + w//2 - 30, 5), f"step {t}", fill="black")
        for row, (prefix, label) in enumerate([("types", "Cells"), ("rd", "Oxygen")]):
            top = 24 + row*(h+4)
            if col == 0:
                draw.text((8, top + h//2), label, fill="black")
            with Image.open(out / f"{prefix}_t{t:04d}.ppm") as frame:
                panel.paste(frame, (left, top))
    panel.save(out / "fig5d.png")
    print("\nSaved", out / "fig5d.png")


if __name__ == "__main__":
    main()
