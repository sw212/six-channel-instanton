# Higher-charge companion checks

From the repository root, run:

```bash
python3 -m pip install -r verification/charge-two-requirements.txt
python3 verification/charge_two.py > /tmp/charge-two-replay.log
diff -u verification/charge-two-reference.log /tmp/charge-two-replay.log
```

The reference was produced with Python 3, NumPy 2.3.5 and SymPy 1.14.0. Its deterministic fixtures cover the singular-frame constraints, decomposable area identity, annular derivative, ADHM covariance and actual two-centre Gram matrix, isolated abstract contacts, compression of the excess normal plane, latitude holonomies, and the Blaschke/vortex midpoint relation. The integration checks use finite step transport with a fixed tolerance. They are not a certificate of the global analytic or topological statements. The original charge-one verification scripts are unchanged.
