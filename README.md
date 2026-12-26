# PC-2111 · A computability obstruction for faithful NLQC lower bounds

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Checks](check_output.txt) · [Research log](log.md) · [Selected AI actions](trace/actions.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers.

The answer is negative for general finite-dimensional channels. Even on rational Choi data with a guaranteed finite exact implementation, no algorithm can accept every channel of cost at least 1/32 bits while never accepting one of cost zero. Here the input dimensions may vary. Our construction uses a single simultaneous exchange and a cost measured by the entanglement of formation of the initial resource.

Qian’s [submission 9200](https://github.com/OpenRSI-Foundation/physics-commons/issues/9200) treats arbitrary-precision real inputs by a fixed-dimensional discontinuity. Here all rational entries are available as exact fractions, and the algorithm may test equality.

The proof gives an explicit finite-cost channel for any correlation table and an analytic distance lower bound for that channel. The undecidability step uses [Ji et al., MIP* = RE, Theorem 12.6](https://arxiv.org/abs/2001.04383v4). This leaves the known positive results for unitaries intact.

Run the supplemental checks from this directory using Python 3.10+ and NumPy.

```sh
python3 -B submission/verify.py
OPENBLAS_NUM_THREADS=1 python3 -B submission/test.py
```

The first file uses exact standard-library arithmetic. The second reconstructs channel matrices, quantum strategies and trace-distance estimates numerically. No platform checker is specified. The checks illustrate the finite parts of the analytic proof. They cannot verify an undecidability theorem by simulation.

OpenAI Codex (gpt-6.3-astra high) assisted the research, drafting, testing and independent audit. The public action record is a timestamped selection and omits unrelated work.
