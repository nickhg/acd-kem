"""One SDA toy at the balanced spec's ratio gamma/eta ~ 200, largest g feasible: gamma=2400, eta=12 (rho=4, g=8), d=320
(GGM necessary t+1 > (gamma-rho)/g = 300). Same harness as toy_shape.py."""
import csv, sys
from toy_shape import run
if __name__ == "__main__":
    r = run((2400, 12, 4, 320, 0)); print(r, flush=True)
    with open("results/toy_shape200.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(r)); w.writeheader(); w.writerow(r)
