"""Crop Heaton Fig. 8 (p.779) into zoomed panels for digitizing r*=0.500 data."""
from PIL import Image

im = Image.open("output_pages/heaton_p17.png")
w, h = im.size
fig8 = im.crop((int(w * 0.12), int(h * 0.53), int(w * 0.92), h))
fig8 = fig8.resize((fig8.width * 2, fig8.height * 2), Image.LANCZOS)
fig8.save("output_pages/heaton_fig8_zoom.png")
print("zoom", fig8.size)

# left half (small xbar, where the squares start) and right half, extra zoom
fw, fh = fig8.size
left = fig8.crop((int(fw * 0.10), int(fh * 0.05), int(fw * 0.55), int(fh * 0.75)))
left = left.resize((left.width * 2, left.height * 2), Image.LANCZOS)
left.save("output_pages/heaton_fig8_left.png")
right = fig8.crop((int(fw * 0.45), int(fh * 0.10), fw, int(fh * 0.80)))
right = right.resize((right.width * 2, right.height * 2), Image.LANCZOS)
right.save("output_pages/heaton_fig8_right.png")
print("left", left.size, "right", right.size)
