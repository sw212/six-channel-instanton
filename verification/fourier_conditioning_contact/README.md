# Replay: Fourier conditioning contact

In this directory run:

```sh
python3 -B verify.py | diff -u reference.txt -
python3 -B independent.py | diff -u independent-reference.txt -
```

The first checker uses only the standard library. The second requires SymPy 1.14.0. They verify the exact physical Fourier, real-structure and curvature identities; the analytic proof is in the companion manuscript. The optional original core replay from the unchanged public repository is `bash verification/check.sh` and `python3 verification/conditioning.py` from the repository root, pinned in core-replay-reference.txt. The new result does not assume the gluing proof.
