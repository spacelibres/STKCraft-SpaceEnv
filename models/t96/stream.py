"""Single-state serial line worker: GSM Re input, external GSM nT output."""
import argparse
import sys
from . import ExternalFieldInput, evaluate

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("drivers", nargs=5, type=float, metavar="VALUE",
                        help="pressure_npa dst_nt by_nt bz_nt tilt_rad")
    args = parser.parse_args()
    try:
        drivers = ExternalFieldInput(*args.drivers)
        drivers.validate()
        print("READY T96 GSM nT", flush=True)
        for line in sys.stdin:
            position = [float(v) for v in line.split()]
            result = evaluate(drivers, position)
            print(" ".join(format(v, ".17e") for v in result), flush=True)
    except (ValueError, TypeError, ArithmeticError) as error:
        print("ERROR " + str(error), flush=True)
        return 2
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
