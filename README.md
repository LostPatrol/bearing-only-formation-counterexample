# A Five-Agent Counterexample in Bearing-Only Formation Control

Research by LostPatrol.

This project studies a five-agent planar formation under the standard bearing-only feedback law. Adding a single backward sensing edge to a spanning leader–first-follower (LFF) graph produces a positive real eigenvalue at the target. The fixed leader and first follower retain their original dynamics.

The exact certificate checks noncollinearity, block stability before augmentation, and the negative determinant after augmentation. The proposed almost-global conclusion uses a center-stable manifold argument and an initial-condition measure argument. That part remains pending independent proof review.

[Construction](COUNTEREXAMPLE.md) · [Original abstract, interpretation and references](SOURCES.md)

## Reproduce

Use Python 3.13. The exact certificate needs SymPy. If NumPy is also installed, the script additionally displays illustrative eigenvalues.

```powershell
python -m pip install -r requirements.txt
python verify_lff.py
```

## Citation and evidence

The Windows run reproduced all exact noncollinearity and determinant checks using SymPy 1.14.0.

Use the immutable release and [CITATION.cff](CITATION.cff) to cite this snapshot. Original materials in this repository are available under the [MIT License](LICENSE). Source excerpts in [SOURCES.md](SOURCES.md) retain their original attribution.

[research-commitment.sha256](research-commitment.sha256) records the SHA-256 digest of a retained research manifest. The manifest contains one UTF-8 LF-terminated entry per selected file, with its SHA-256 and relative path separated by two spaces. To verify a later disclosure, compare the supplied manifest's hash with this release, then hash each supplied file and compare it with its manifest entry. A match links the disclosed bytes to the digest recorded at release.
