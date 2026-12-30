import argparse,sys
from . import __version__
def main(argv=None):
    p=argparse.ArgumentParser(description="Experimental camera-independent Chae Bayer self-calibration")
    p.add_argument("--version",action="version",version=__version__)
    p.add_argument("--lights",required=True,help="Directory of overlapping shifted and rotated RAW scene exposures")
    p.add_argument("--darks",required=True,help="Directory of capped RAW darks at matching ISO and exposure")
    p.add_argument("--flats",help="Optional independent uniform-source RAWs at same settings")
    p.add_argument("--flat-darks",help="Matched capped darks if conventional flats use a different exposure time")
    p.add_argument("--output",required=True,help="New or empty destination directory")
    p.add_argument("--scratch",help="Existing scratch directory for temporary dark arrays; defaults to output")
    p.add_argument("--cell",type=int,default=24,help="Even block size in sensor photosites (default 24)")
    p.add_argument("--iterations",type=int,default=200)
    p.add_argument("--penalty",type=float,default=2.)
    a=p.parse_args(argv)
    try:
        from .pipeline import run
        report=run(a)
        return 0 if report["status"]=="provisionally_passed_internal_checks" else 2
    except Exception as e:
        print(f"CHAE stopped: {e}",file=sys.stderr)
        return 1
if __name__=="__main__":sys.exit(main())
