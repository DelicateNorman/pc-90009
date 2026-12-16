# Minimum internal dimension for PC-90009 at small gap

[Proof (PDF)](proof.pdf) · [Markdown](proof.md) · [Checks](check_output.txt) · [Work log](log.md) · [Original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/298)

For each fixed gap $0<q\le1/2$ and margin $0<s<1-q$, the smallest
number of modes per cell needed to **approach** the unrestricted
infimum is three. Two modes are separated from that value by
an explicit positive amount. See Section 5 for a fully specified
three-mode choice beating all two-mode choices at $q=1/2,s=1/4$.
Large but fixed onsite terms are allowed. There is no claim that
any finite choice attains the infimum.

The formula for the value is from [#625](https://github.com/OpenRSI-Foundation/physics-commons/issues/625).
The proof gives the dependencies on the earlier solutions and
rederives the estimates used. [#1537](https://github.com/OpenRSI-Foundation/physics-commons/issues/1537)
is a separate verifier for another family; no official checking
program is specified for this problem.

## Reproduce

Python 3.12.3; SymPy 1.14.0 for the physical matrices and
python-flint 0.9.0 for the Arb bounds. Run from this directory
without optimization, as assertions are part of the checks:

```sh
python3 -IB witness.py
python3 -IB physical.py
python3 -IB bounds.py
```

- The first command needs only the standard library. It verifies
  the strict comparison in Section 5 by exact rational substitution.
- The second builds physical matrices with rational rotations,
  checks the shifted characteristic polynomials by a Routh array
  and compares both end Gram matrices and an individual entry.
  A nonpositive leading pivot is a rejection, never a pass.
- The third checks analytic margins on samples, tests damaged
  inputs, and encloses the example separation term in (2).
  Those finite tests do not establish the universal quantifiers;
  see the all-length proof in Section 3.

Rebuild the PDF with Pandoc, TeX Live and the supplied style:

```sh
pandoc proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

## Attribution and records

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST),
equal contributions (50% each): supervision and computational
resources. OpenAI Codex (gpt-6.3-astra xhigh) for research,
derivation, tests, code and writing.

[Redacted trajectory](trace/actions.jsonl): timestamped research
calls and outputs from source comparison to drafting and checks.
Mixed operations are restricted to this project, some calls are
described by purpose and large external texts are excerpted.
An empty output field denotes no emitted text. Read with the
work log; this is not a full conversation export. The scripts in
this directory are the standalone reproduction path.

Problem setting adapted from Kangqiao Liu's proposal on Physics
Commons (CC BY 4.0). Original text and data here: CC BY 4.0.
Original code: Apache-2.0.
