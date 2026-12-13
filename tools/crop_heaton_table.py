"""Crop the r* = 0.5 block columns (xbar, Nuii, theta_ii-theta_mi) from the rotated page."""
from PIL import Image

im = Image.open("output_pages/heaton_p12.png").rotate(-90, expand=True)
w, h = im.size
# rightmost 418 px held theta columns; xbar/Nuii are just left of them
block = im.crop((int(w * 0.60), int(h * 0.28), int(w * 0.80), int(h * 0.55)))
block = block.resize((block.width * 2, block.height * 2), Image.LANCZOS)
block.save("output_pages/heaton_p12_r05_nuii.png")
print("written", block.size)
