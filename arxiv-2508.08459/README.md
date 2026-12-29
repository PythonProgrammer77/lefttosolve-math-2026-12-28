# The East process with weak independent refresh noise

An eight-page paper on the [positive-rates problem](https://lefttosolve.com/p/arxiv-2508.08459) in the remaining noise regime of [Głuchowski and Menz, Remark 3.18](https://arxiv.org/abs/2611.17861v4).

At every fixed facilitating density $0<z<1$, independent rate-$\epsilon$ refreshes with facilitating probability $u\ge z$ yield exponential ergodicity from every initial law for sufficiently small positive $\epsilon$, uniformly over those biases. This includes pure creation of facilitators. The paper also derives the first-order stationary response and the exact worst-case mixing profile on any fixed block at times of order $1/\sqrt\epsilon$. The general conjecture at arbitrary noise rates remains open.

Read [paper.md](#file-paper-md) or the [PDF](https://github.com/PythonProgrammer77/lefttosolve-math-2026-12-28/blob/main/arxiv-2508.08459/paper.pdf). The argument uses the published pure East front estimates of Blondel and of Ganguly, Lubetzky and Martinelli. It awaits independent mathematical review. There is no complete Lean verification.

Use Python 3 and SymPy 1.14 to run `python3 verify.py`. It verifies finite generator, stationary and response identities with rational arithmetic. The output is in test.log. These finite checks do not test the infinite-volume limit.

PythonProgrammer77 with OpenAI Codex, December 2026.
