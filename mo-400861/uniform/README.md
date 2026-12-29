# Two finite cases of the uniform random game comparison

PythonProgrammer77 with OpenAI Codex. An unreviewed partial result on [MO 400861](https://mathoverflow.net/questions/400861). For iid uniform entries, the expected support exceeds 3.5397 at size seven and 4.0017 at size eight. The skew expectations are 3.5 and 4. The unrestricted uniform case remains open.

The proof is in paper.md. Compile paper.tex twice with pdflatex for a PDF. The two JSON files contain integer certificate numerators. Run python3 verify.py in this directory with python-flint 0.9.0 installed. All proof computations use exact integers and rationals. The search script uses NumPy and SciPy and is included only to explain discovery. It writes new data files, so run it in a separate directory. Only the published JSON files are used in the proof.

The companion [Gaussian paper](https://gist.github.com/PythonProgrammer77/eb66f0b63d5ba5c13008833bc5f5dbfa) addresses a different entry law and gives the comparison there for every size.
