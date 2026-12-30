"""Optional, one-paper-at-a-time retrieval from publicly accessible sources.

Files are personal/local copies, not public repository assets. No calibration
operation calls this script. Only ordinary public requests are attempted.
"""
from pathlib import Path
import argparse
import sys
import urllib.request

PAPERS = {
    "chae2004a": ("Chae_2004a_Halpha.pdf",
                 "https://earthshine.thejll.com/wp-content/uploads/imported-media/documents/1318584261.pdf"),
    "gleisner2008": ("Gleisner_Thejll_2008_DMI_SR08-02.pdf",
                     "https://www.dmi.dk/fileadmin/Rapporter/SR/sr08-02.pdf"),
    "xu2016": ("Xu_2016_maximum_correntropy.pdf",
               "https://iopscience.iop.org/article/10.3847/0004-637X/827/2/137/pdf"),
}
MAX_BYTES = 20 * 1024 * 1024

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paper", nargs="?", choices=PAPERS)
    parser.add_argument("--list", action="store_true", help="List download keys without downloading")
    args = parser.parse_args()
    if args.list:
        for key, (name, url) in PAPERS.items():
            print(f"{key}: {name}  {url}")
        return 0
    if not args.paper:
        parser.error("Choose one paper or use --list")
    name, url = PAPERS[args.paper]
    out = Path(__file__).resolve().parent / "local-papers" / name
    if out.exists():
        print(f"Already present: {out}")
        return 0
    try:
        # Keep network and storage bounded. Refuse non-PDF responses.
        request = urllib.request.Request(url, headers={"User-Agent": "CHAE-literature/1.0"})
        with urllib.request.urlopen(request, timeout=30) as response:
            data = response.read(MAX_BYTES + 1)
        if len(data) > MAX_BYTES or not data.startswith(b"%PDF"):
            raise ValueError("Not a PDF or file exceeds 20 MiB")
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("xb") as f:
            f.write(data)
        print(f"Saved {name}: {len(data):,} bytes to {out}")
        return 0
    except Exception as exc:
        print(f"Could not retrieve {name}: {exc}\nOpen the original source in your browser: {url}", file=sys.stderr)
        return 1

if __name__ == "__main__":
    sys.exit(main())
