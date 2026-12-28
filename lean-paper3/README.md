# Paper III: spectral-rigidity pilot

The pilot encodes scalar diagonal entries of AᵀG + GA for
A = [[eta,-gamma],[gamma,eta]] and G = [[a,c],[c,b]].
It does not formalize the matrix correspondence itself or construct an
arithmetic invariant metric. It is not an RH proof.

The 20 theorem declarations cover six rigidity/Casimir statements, three
generic observation statements, five prime arithmetic/real exponent
statements, one radial distinction statement, one pointwise passivity
identity, and four signed ramp/Schur statements. Full complex three-prime
injectivity, entropy limits, convolution and integrated dissipation,
infinite-dimensional Schur extension and the arithmetic compatibility
bridge are not formalized.

## Replay

From this directory:

    lake exe cache get
    lake build StructuralSpectralRigidity
    lake env lean Check.lean > axiom-report.txt
    python3 audit.py axiom-report.txt

The audit validates the explicitly inventoried scalar module using a
restricted source declaration convention, not a general Lean parser.
Only propext, Classical.choice and Quot.sound are allowed.
See VERIFICATION.md for historical evidence and remaining gates.
