"""Read explicit model, energy thresholds and GEO positions as JSON."""
import json
import sys
from . import evaluate_geo

def main():
    try:
        request = json.load(sys.stdin)
        if set(request) != {"model", "energies_mev", "positions_geo_re"}:
            raise ValueError("require model, energies_mev and positions_geo_re only")
        result = evaluate_geo(request["model"], request["energies_mev"], request["positions_geo_re"])
        json.dump(result, sys.stdout, allow_nan=False)
        sys.stdout.write("\n")
    except (ValueError, TypeError, KeyError, ArithmeticError) as error:
        print(str(error), file=sys.stderr)
        return 2
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
