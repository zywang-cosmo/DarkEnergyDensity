"""Report weighted posterior intervals for the five density knots from Cobaya chains."""
import argparse

from getdist import loadMCSamples

from dark_energy.theory import PARAMETERS, REDSHIFTS

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("chain_root", help="Cobaya output prefix, for example chains/density")
parser.add_argument("--discard", type=float, default=.3, help="Initial fraction to discard per chain")
args = parser.parse_args()
if not 0 <= args.discard < 1:
    parser.error("--discard must be in [0, 1)")
samples = loadMCSamples(args.chain_root, settings={"ignore_rows": args.discard})
print("redshift  median_X  lower_16%  upper_84%")
for name, z in zip(PARAMETERS, REDSHIFTS[1:], strict=True):
    values = getattr(samples.getParams(), name)
    median, low, high = [samples.confidence(values, q, upper=False) for q in (.5, .16, .84)]
    print(f"{z:8.4f}  {median:8.4f}  {low:9.4f}  {high:9.4f}")
