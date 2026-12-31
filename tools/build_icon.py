"""Draw packaging/icon.ico and icon.icns: a plasmid with one feature.

    python tools/build_icon.py        # needs Pillow

The results are checked in, so a build does not need Pillow.
"""

import pathlib

from PIL import Image, ImageDraw

OUT = pathlib.Path(__file__).resolve().parents[1] / "packaging"
SIZE = 1024


def draw() -> Image.Image:
    # Four times the size and scaled down, which is Pillow's way to a
    # smooth edge.
    n = SIZE * 4
    image = Image.new("RGBA", (n, n), (0, 0, 0, 0))
    pen = ImageDraw.Draw(image)
    pen.rounded_rectangle((n * .04, n * .04, n * .96, n * .96),
                          radius=n * .21, fill="#2f6f4f")
    ring = (n * .22, n * .22, n * .78, n * .78)
    pen.arc(ring, 0, 360, fill="#ffffff", width=int(n * .075))
    pen.arc(ring, -62, 38, fill="#f2b84b", width=int(n * .075))
    r = n * .068
    x, y = n * .5, n * .2575
    pen.ellipse((x - r, y - r, x + r, y + r), fill="#ffffff")
    return image.resize((SIZE, SIZE), Image.LANCZOS)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    icon = draw()
    icon.save(OUT / "icon.ico",
              sizes=[(s, s) for s in (16, 24, 32, 48, 64, 128, 256)])
    icon.save(OUT / "icon.icns")
    icon.resize((256, 256), Image.LANCZOS).save(OUT / "icon.png")
