# Dose escalation simulator

Shows how trial designs behave before anyone runs a real trial.

**Find a dose:** compares 3+3, BOIN and CRM on made-up side-effect rates. It shows how often each picks the right dose, how many people are treated above it, and the average trial size. You can follow a single simulated trial group by group and print the BOIN decision table.

**Compare two groups:** a trial with a yes-or-no result and one early look, judged by a significance test (O'Brien-Fleming, Pocock or Haybittle-Peto limits) or by Bayesian probability.

Everything runs in the browser. There is no server, no key and no network access.

## Rules used

| Design | Rules |
|---|---|
| 3+3 | The dose chosen is the highest with at most 1 of 6 people having a dose-limiting side effect (DLT), with six treated there |
| BOIN | Default limits (0.6 and 1.4 times the target); a dose is removed when the chance it is above target passes 95%, from three people on; final choice by isotonic regression |
| CRM | One-parameter power model, normal prior with variance 1.34, skeleton by Lee and Cheung's method; no skipping doses, no going up straight after a group at or above the target rate |

BOIN and CRM stop at the maximum size, or once enough people are treated at a dose and the rule says to stay.

## Checks

The tests compare BOIN's limits and decisions with the published tables (Yuan and others 2016), 3+3 with exact chances, BOIN with a separate Python simulation, CRM estimates with numerical integration, and the early-look limits with SciPy.

## Limits

Proof of concept, not validated. For planning and learning only, never for choosing a dose for a real person. Side effects are assumed to be known before the next group starts. Combinations of drugs, late side effects and dose-finding on benefit are not covered.

## Change it

    python3 build.py                 # joins src/ into index.html
    node --test "tests/*.mjs"        # runs the checks
    python3 tests/make_reference.py  # rebuilds the reference numbers (needs numpy and scipy)

GitHub Pages serves `index.html` from the main branch.
