# Small cases and a simulation

`check_labels.py` checks in rational arithmetic, for three and four candidates: with uniformly random pairs each pair duels once on average, the law of the output and the mean number of pairs drawn, also for arbitrary chances of winning; two adaptive rules, with the means 102 and 2.015 quoted in the text; the law of the knock-out quoted in the introduction; Wilson's sampler for two to five candidates; and the value 8/3 for three candidates.

`check_order.py` simulates the dyadic order for two hypotheses with a fixed seed. It gives the numbers in the remark on the constant. They are estimates without a certificate.

`check_stacks.py` simulates, with a fixed seed, the sampler with stored samples: the law for three candidates, and the mean numbers of samples quoted in the text. It has no certificate.

No proof uses these numbers. Commands, a few seconds each:

- `python3 check_labels.py` (standard library); the output must equal `check_labels.txt`
- `uv run --no-project --with numpy==2.5.5 python check_order.py`; the output must equal `check_order.txt`
- `python3 check_stacks.py` (standard library, about ten seconds); the output must equal `check_stacks.txt`

`runs/RUNS.json` holds the hashes.
