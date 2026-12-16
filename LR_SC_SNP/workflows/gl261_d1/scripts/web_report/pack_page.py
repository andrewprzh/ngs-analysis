"""Make the published Page embed from the full-resolution GL261 report."""
import base64
import gzip
from io import BytesIO
from pathlib import Path

from bs4 import BeautifulSoup
from PIL import Image


ROOT = Path(__file__).resolve().parents[2] / "web_report"
MAX_EMBED_BYTES = 1_048_576


def data_uri(mime, content):
    return f"data:{mime};base64," + base64.b64encode(content).decode("ascii")


def pack():
    page = BeautifulSoup((ROOT / "index.html").read_bytes(), "html.parser", from_encoding="utf-8")
    for image in page.find_all("img"):
        raw = base64.b64decode(image["src"].split(",", 1)[1])
        with Image.open(BytesIO(raw)) as original:
            detailed = "H&E fields" in image["alt"] or "local VAF" in image["alt"] or original.format == "PNG"
            size = 900 if detailed else 680
            original.thumbnail((size, size), getattr(Image, "Resampling", Image).LANCZOS)
            buf = BytesIO()
            original.save(buf, "WEBP", quality=72, method=6)
        image["src"] = data_uri("image/webp", buf.getvalue())
        image["loading"] = "eager"

    for link in page.select("a[download]"):
        name = link["download"]
        if name.endswith(".gz"):
            continue
        raw = base64.b64decode(link["href"].split(",", 1)[1])
        link["download"] = name + ".gz"
        link["href"] = data_uri("application/gzip", gzip.compress(raw, mtime=0))
        link.find("span").string = f"{name}.gz  ↓"
    page.select_one("#downloads .section-head p").string = (
        "Download gzip-compressed, tab-separated tables for independent analysis. "
        "The full-resolution HTML attachment also contains the original downloads."
    )
    content = str(page).encode("utf-8")
    if len(content) > MAX_EMBED_BYTES:
        raise ValueError(f"Report exceeds the Page embed limit ({len(content):,} bytes)")
    dest = ROOT / "gl261-page.html"
    temp = dest.with_suffix(".tmp")
    temp.write_bytes(content)
    temp.replace(dest)


if __name__ == "__main__":
    pack()
