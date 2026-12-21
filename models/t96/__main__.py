"""Read one explicit-input JSON request from stdin; emit one JSON result."""
import json
import sys
from . import ExternalFieldInput, evaluate

def main():
    try:
        request = json.load(sys.stdin)
        if set(request) != {"drivers", "positions_gsm_re"}:
            raise ValueError("request requires only drivers and positions_gsm_re")
        drivers = ExternalFieldInput(**request["drivers"])
        result = [evaluate(drivers, position) for position in request["positions_gsm_re"]]
        json.dump({"model": "T96 external", "coordinate_system": "GSM",
                   "field_unit": "nT", "position_unit": "Re=6371.2 km",
                   "drivers": request["drivers"], "field_gsm_nt": result}, sys.stdout,
                  allow_nan=False)
        sys.stdout.write("\n")
    except (ValueError, TypeError, KeyError, OverflowError, ArithmeticError) as error:
        print(str(error), file=sys.stderr)
        return 2
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
