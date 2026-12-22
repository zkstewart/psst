# A stand-in for BINge, which records its arguments (one call per line, separated by '|')
# in $STUB_DIR/binge.log, and fails if $STUB_FAIL names its mode.
import os, sys

with open(os.path.join(os.environ["STUB_DIR"], "binge.log"), "a") as fileOut:
    fileOut.write("|".join(sys.argv[1:]) + "\n")
if os.environ.get("STUB_FAIL") == sys.argv[1]:
    sys.exit(1)
