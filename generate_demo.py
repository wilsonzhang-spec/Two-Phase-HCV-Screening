"""Generate fictional cohorts; no source workbook is read."""
import csv
import math
import random
from pathlib import Path

rng = random.Random(20261217)
markers = ["AFU", "ALP", "ALT", "AST", "DBIL", "GGT", "TBA", "TBIL"]
# Arbitrary simulation parameters: median, log-scale SD, outcome shift.
params = [(27,.44,.15),(79,.36,.12),(28,.65,.67),(29,.50,.36),
          (3.4,.56,.17),(34,.78,.36),(5.2,.70,.18),(12,.46,.13)]
rates = {
    "development": [.09,.18,.01,.01,.04,.02,.015,.01],
    "test": [.09,.18,.01,.01,.04,.02,.015,.01],
    "temporal": [.14,.02,.01,.01,.02,.14,.14,.02],
}
rows = []
for cohort, n, positive in [("development",290,48),("test",125,21),("temporal",197,41)]:
    outcomes = [1]*positive + [0]*(n-positive)
    rng.shuffle(outcomes)
    for y in outcomes:
        z = rng.gauss(0,1)
        shift = .10 if cohort == "temporal" else 0
        anti = math.exp(math.log(4.6) + .72*y + .70*rng.gauss(0,1) + shift)
        values = [round(math.exp(math.log(m) + s*(.35*z + math.sqrt(1-.35**2)*rng.gauss(0,1)) + b*y + shift),3)
                  for m,s,b in params]
        values = ["" if rng.random() < rate else v for v,rate in zip(values,rates[cohort])]
        rows.append([cohort,y,round(anti,3),*values])
rng.shuffle(rows)
path = Path(__file__).resolve().parent / "synthetic_data.csv"
with path.open("w", newline="", encoding="utf-8") as f:
    writer=csv.writer(f)
    writer.writerow(["ID","cohort","R","Alinity",*markers])
    for i,row in enumerate(rows, 1):
        writer.writerow([f"SIM{i:04d}",*row])
