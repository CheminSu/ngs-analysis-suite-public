#!/usr/bin/env python3
"""Generate app icon for NGS Gemma Viewer"""
from PIL import Image, ImageDraw, ImageFont
import math
import random

SIZE = 512
img = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))
draw = ImageDraw.Draw(img)

cx, cy = SIZE // 2, SIZE // 2

# Background: deep blue-green gradient circle (clinical/science feel)
for i in range(240, 0, -1):
    r = int(i * (SIZE * 0.47) / 240)
    t = i / 240
    red = int(20 * (1 - t) + 10 * t)
    green = int(60 * (1 - t) + 180 * t)
    blue = int(160 * t + 100 * (1 - t))
    alpha = int(255 * (0.6 + 0.4 * t))
    draw.ellipse([cx - r, cy - r, cx + r, cy + r],
                 fill=(red, green, blue, alpha))

# Inner glow (warm center)
for i in range(80, 0, -1):
    r = int(i * (SIZE * 0.26) / 80)
    t = i / 80
    alpha = int(50 * t)
    draw.ellipse([cx - r, cy - r, cx + r, cy + r],
                 fill=(100, 200, 240, alpha))

# DNA double helix in background (subtle)
for strand in range(2):
    offset = math.pi if strand else 0
    for i in range(60):
        t = i / 60
        y = int(cy - SIZE * 0.35 + t * SIZE * 0.7)
        x = int(cx + math.sin(t * 4 * math.pi + offset) * SIZE * 0.12)
        sr = 4
        alpha = int(80 + 40 * math.sin(t * math.pi))
        color = (120, 200, 255, alpha) if strand == 0 else (80, 230, 180, alpha)
        draw.ellipse([x - sr, y - sr, x + sr, y + sr], fill=color)
        # Rungs connecting the strands
        if strand == 0 and i % 5 == 0:
            x2 = int(cx + math.sin(t * 4 * math.pi + math.pi) * SIZE * 0.12)
            draw.line([x, y, x2, y], fill=(100, 180, 220, 50), width=2)

# Main element: rounded rectangle (viewer/panel shape)
panel_w = int(SIZE * 0.58)
panel_h = int(SIZE * 0.42)
px0 = cx - panel_w // 2
py0 = cy - panel_h // 2 - 10
px1 = cx + panel_w // 2
py1 = cy + panel_h // 2 - 10
draw.rounded_rectangle([px0, py0, px1, py1], radius=36,
                       fill=(255, 255, 255, 230))

# Tab bar on top of panel
tab_h = 28
tab_w = panel_w // 4
for i in range(4):
    tx0 = px0 + i * tab_w + 2
    tx1 = tx0 + tab_w - 4
    ty0 = py0 - tab_h + 6
    ty1 = py0 + 4
    active = (i == 0)
    fill = (255, 255, 255, 240) if active else (200, 210, 230, 180)
    draw.rounded_rectangle([tx0, ty0, tx1, ty1], radius=10, fill=fill)

# "NGS" text inside panel
def load_font(size):
    for path in (
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/TTF/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
    ):
        try:
            return ImageFont.truetype(path, size)
        except OSError:
            continue
    return ImageFont.load_default()

font_large = load_font(110)
text = "NGS"
bbox = draw.textbbox((0, 0), text, font=font_large)
tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
tx = cx - tw // 2 - bbox[0]
ty = cy - th // 2 - 18 - bbox[1]

# Shadow
for offset in range(3, 0, -1):
    draw.text((tx + offset, ty + offset), text, font=font_large,
              fill=(20, 80, 140, 60))
# Main text
draw.text((tx, ty), text, font=font_large, fill=(30, 90, 160, 255))

# Small "Gemma" label below
font_small = load_font(48)
sub = "Gemma"
bbox2 = draw.textbbox((0, 0), sub, font=font_small)
sw = bbox2[2] - bbox2[0]
sx = cx - sw // 2 - bbox2[0]
sy = ty + th + 8
draw.text((sx, sy), sub, font=font_small, fill=(60, 140, 200, 220))

# Sparkle dots around the circle
random.seed(42)
for _ in range(16):
    angle = random.uniform(0, 2 * math.pi)
    dist = random.uniform(SIZE * 0.38, SIZE * 0.46)
    sx = int(cx + math.cos(angle) * dist)
    sy = int(cy + math.sin(angle) * dist)
    sr = random.randint(3, 6)
    draw.ellipse([sx - sr, sy - sr, sx + sr, sy + sr],
                 fill=(150, 220, 255, random.randint(100, 200)))

# Save
out_dir = "/home/user/NGS/scripts/gemma"
img.save(f"{out_dir}/icon.png")
for size in [256, 128, 64, 48]:
    resized = img.resize((size, size), Image.LANCZOS)
    resized.save(f"{out_dir}/icon_{size}.png")

print("NGS Gemma Viewer icons generated.")
