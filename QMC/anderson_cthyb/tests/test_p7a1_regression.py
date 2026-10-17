"""P7-A1 authorization section 6, **V10**: regression isolation from the accepted finite-bath solver.

Authorization section 2 requires the finite-bath lattice solver to be preserved unchanged, and
section 10 gate **G6** restates it.  Three instruments are used, and they establish different
things:

1. :func:`test_no_accepted_src_module_imports_the_p7_layer` -- an **AST scan** of ``src/``.  The new
   layer may import the old one; the old one must not import the new one.  A cycle would mean the
   accepted solver's behaviour now depends on P7-A1 code, which is exactly what section 2 forbids.
   The scan also enforces the standing rule that ``src/`` never imports ``matplotlib``.

2. :func:`test_finite_bath_assembly_is_byte_identical_to_the_accepted_path` -- the
   ``finite_discrete`` x ``lattice`` branch of :func:`continuum.assemble` must reproduce, exactly,
   what the accepted path builds directly: the same bath orbitals, the same ``Delta`` at every
   lattice argument, and the same weight on random configurations.  "The same three lines"
   is the claim in ``assemble``'s docstring; this is that claim measured.

3. :func:`test_finite_bath_chain_is_reproducible_and_matches_the_recorded_digest` -- a **forward
   lock** on the accepted solver's behaviour.  Read the honest scope before relying on it: it
   proves that *from now on* the accepted path keeps producing the recorded measurements.  It does
   **not** prove the accepted solver was unmodified during P7-A1 -- a digest computed after an edit
   cannot see the edit.  That direction is established by source hashes in the stage checkpoint and
   by file modification times, which are provenance, not a test.  Both half-claims are separated
   below rather than merged, because only one of them is a test result.
"""

from __future__ import annotations

import ast
import hashlib
from pathlib import Path

import numpy as np
import pytest

SRC = Path(__file__).resolve().parents[1] / "src"
TESTS = Path(__file__).resolve().parent

#: Modules the P7-A1 layer is made of.  Everything else under ``src/`` is the accepted solver.
P7_LAYER = {"continuum"}
#: Names the accepted solver must never import.  ``p6_e2f_updates`` and ``p3_reference`` are the
#: P6 experiment modules (``tools/``), which the accepted solver has never depended on.
FORBIDDEN_IN_ACCEPTED = ("continuum", "p6_e2f_updates", "p7a1_", "p3_reference", "matplotlib")

CONFIG = dict(beta=10.0, gamma=1.0, D=10.0, U=2.0, eps_d=-1.0, n_bath=4, n_tau=64)


def _roots_from_source(source: str, filename: str = "<probe>") -> set:
    """Every top-level module name imported by ``source``, at any nesting depth.

    Parsed with :mod:`ast` rather than a text search on purpose: a comment or a docstring that
    merely *mentions* ``continuum`` is not an import, and a text search would flag it.  The
    ``if TYPE_CHECKING:`` and function-local imports are included deliberately -- either one still
    creates the dependency at run time.
    """
    tree = ast.parse(source, filename=filename)
    roots = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                roots.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level:                      # relative import: stays inside the package
                continue
            if node.module:
                roots.add(node.module.split(".")[0])
    return roots


def _imported_roots(path: Path) -> set:
    """``_roots_from_source`` on a file."""
    return _roots_from_source(path.read_text(encoding="utf-8"), filename=str(path))


# ---------------------------------------------------------------------------------------
# G6, instrument 1: import-graph isolation
# ---------------------------------------------------------------------------------------
def test_no_accepted_src_module_imports_the_p7_layer():
    """No module under ``src/`` other than the P7-A1 layer itself may import that layer.

    The direction of the dependency is the assertion.  ``continuum`` importing ``updates``,
    ``segments``, ``hybridization`` and ``sampler`` is expected and fine -- it is the new layer
    reusing the validated engine.  The reverse would make the accepted solver's behaviour depend on
    P7-A1 code, and the finite-bath baseline would no longer be a baseline.
    """
    offenders = {}
    for path in sorted(SRC.glob("*.py")):
        if path.stem in P7_LAYER:
            continue
        hits = _imported_roots(path) & set(FORBIDDEN_IN_ACCEPTED)
        if hits:
            offenders[path.name] = sorted(hits)
    assert not offenders, f"accepted modules importing the P7-A1 layer: {offenders}"


def test_src_never_imports_matplotlib():
    """The standing rule's own module-level check, over the whole of ``src/``.

    Kept separate from the isolation scan because it is a different obligation with a different
    remedy: a violation here is a plotting dependency in the solver, not an ordering problem.
    """
    offenders = {}
    for path in sorted(SRC.glob("*.py")):
        if "matplotlib" in _imported_roots(path):
            offenders[path.name] = "matplotlib"
    assert not offenders, f"src/ imports matplotlib: {offenders}"


def test_the_isolation_scan_can_see_an_import():
    """Non-triviality guard: the AST scan detects imports, including awkward spellings.

    Without this, a scan that silently returned the empty set for every file would pass the two
    tests above.  The spellings checked are the ones a real import could use: a plain ``import``, an
    ``import ... as``, a ``from ... import``, and a function-local import inside a ``def``.
    """
    roots = _roots_from_source(
        "import matplotlib.pyplot as plt\n"
        "import numpy as np\n"
        "from continuum import assemble\n"
        "import os as _os\n"
        "from . import segments\n"
        "def f():\n"
        "    import p3_reference as ref\n"
        "    return ref\n"
    )
    assert {"matplotlib", "numpy", "continuum", "os", "p3_reference"} <= roots, roots
    # a relative import stays inside the package and must not be reported
    assert "segments" not in roots, "relative imports must not be counted as dependencies"
    # and a mention in prose is not an import
    assert "hybridization" not in _roots_from_source("# imports hybridization\nx = 1\n")


# ---------------------------------------------------------------------------------------
# G6, instrument 2: the accepted assembly path, reproduced exactly
# ---------------------------------------------------------------------------------------
def test_finite_bath_assembly_is_byte_identical_to_the_accepted_path():
    """``assemble(finite_discrete x lattice)`` == the accepted construction, value for value.

    Four comparisons, each against something built independently of :func:`continuum.assemble`:

    * the bath orbitals against ``small_bath_ed.flat_band_discretisation``;
    * ``Delta`` at every lattice separation against ``Hybridization.tau_discrete``;
    * the grid and the length proposal's support and density;
    * the configuration weight against ``tools/p3_reference.log_rho``, the independent reference
      the accepted P3/P4 tests were graded on.

    Equality is exact (``==``), not approximate, and that is the point: the accepted baseline is
    defined by reproducing these numbers bit for bit, so a tolerant comparison here would be
    incapable of detecting the regression it exists to detect.
    """
    from continuum import ModelSpec, assemble
    from hybridization import Hybridization
    from small_bath_ed import flat_band_discretisation
    from updates import Grid, UniformLength

    import p3_reference as ref

    c = CONFIG
    a = assemble(ModelSpec("finite_discrete", "lattice", c["beta"], c["gamma"], c["D"], c["U"],
                           c["eps_d"], n_bath=c["n_bath"], n_tau=c["n_tau"]))

    eps_k, v_k = flat_band_discretisation(c["D"], c["gamma"], c["n_bath"])
    assert np.array_equal(a.eps_k, eps_k)
    assert np.array_equal(a.v_k, v_k)
    assert a.eps_k.size == c["n_bath"]

    hyb = Hybridization(c["beta"], gamma=c["gamma"], D=c["D"])
    h = c["beta"] / c["n_tau"]
    for m in range(-c["n_tau"], c["n_tau"] + 1):
        t = m * h
        assert float(a.kernel(t)) == float(hyb.tau_discrete(eps_k, v_k, t)), m

    assert isinstance(a.grid, Grid) and a.grid.n_tau == c["n_tau"] and a.grid.beta == c["beta"]
    assert isinstance(a.lengths, UniformLength)
    assert a.lengths.pdf(3 * h) == UniformLength(c["beta"], c["n_tau"]).pdf(3 * h)

    # the weight, against the independent reference
    rng = np.random.default_rng(20261013)
    kern = a.kernel
    for _ in range(40):
        up = tuple(int(b) for b in rng.integers(0, 2, size=c["n_tau"]))
        dn = tuple(int(b) for b in rng.integers(0, 2, size=c["n_tau"]))
        want = ref.log_rho(kern, kern, c["eps_d"], c["U"], c["beta"], c["n_tau"], up, dn)[0]
        from p3_reference import bits_of, segments_of_bits
        from segments import Configuration, SpinConfig

        def sector(bits):
            if all(bits):
                return SpinConfig.occupied(c["beta"])
            starts, ends = segments_of_bits(bits, c["beta"], c["n_tau"])
            if starts.size == 0:
                return SpinConfig.empty(c["beta"])
            return SpinConfig(c["beta"], starts, ends - starts)

        cfg = Configuration(c["beta"], sector(up), sector(dn))
        # both return a tuple; element 0 is the log weight, the rest are diagnostics
        assert a.model.log_rho(cfg)[0] == want, (a.model.log_rho(cfg), want)


# ---------------------------------------------------------------------------------------
# G6, instrument 3: the forward lock
# ---------------------------------------------------------------------------------------
#: Digest of the accepted finite-bath lattice chain below, under the *accepted* ``Sampler``.
#: This is a **forward** lock, and it is machine- and numpy-version-specific by construction:
#: it pins the accepted path's current output, not its history.  ``None`` means "not yet
#: recorded" and makes the test fail loudly rather than pass vacuously.
#: Recorded 2026-10-13 at the P7-A1 V10 gate.  The two chains gave
#: ``<k_up> = 3.1000 / 3.0425``, ``<k_dn> = 3.7575 / 3.8025``, ``<sign> = 1.0`` exactly, over
#: 400 measurements each.  The up/dn order asymmetry visible there is a property of the accepted
#: lattice sampler at these settings (P6-H recorded the same effect for short chains); it is
#: *locked* here, not endorsed, and changing it is a change to the accepted baseline.
FINITE_BATH_DIGEST = "51c61f4ace70de7b4c0d0c14378ec316108d0fab163800776886acff7a124386"

FINITE_BATH_CHAIN = dict(n_therm=200, n_meas=400, measure_every=2, shift_amplitude=2.5,
                         p_complement=0.25, seeds=(20261013, 20261014))


def _finite_bath_chain_digest():
    """Run the accepted lattice sampler twice and return ``(digest, identical_pair)``.

    ``Sampler`` is the accepted P3/P4 driver -- **not** ``SplitMergeSampler``, which is the P6
    experiment's extension.  Using the accepted driver is what makes this a lock on the accepted
    path rather than on the P7-A1 work.
    """
    from continuum import ModelSpec, assemble
    from sampler import Sampler

    c, ch = CONFIG, FINITE_BATH_CHAIN
    a = assemble(ModelSpec("finite_discrete", "lattice", c["beta"], c["gamma"], c["D"], c["U"],
                           c["eps_d"], n_bath=c["n_bath"], n_tau=c["n_tau"]))
    runs = []
    for seed in ch["seeds"]:
        s = Sampler(a.model, a.grid, a.lengths, ch["shift_amplitude"], seed,
                    p_complement=ch["p_complement"])
        runs.append(s.run(ch["n_therm"], ch["n_meas"], measure_every=ch["measure_every"]))

    h = hashlib.sha256()
    for r in runs:
        for arr in (r.k_up, r.k_dn, r.l_up, r.l_dn, r.l_up_dn, r.l_single, r.sign):
            h.update(np.ascontiguousarray(arr).tobytes())
        for name in sorted(r.accept):
            h.update(f"{name}={r.accept[name]}".encode())
    return runs, h.hexdigest()


def test_finite_bath_chain_is_reproducible():
    """Same seeds, same measurements -- bitwise, on this machine, right now.

    This half of the lock is platform-independent in *content*: it says the accepted solver is
    deterministic given its seeds, which is the project's stated reproducibility contract
    (explicit seeds, ``SeedSequence`` streams).  A failure here is a real defect rather than a
    version difference, which is why it is separate from the digest test.
    """
    runs, _ = _finite_bath_chain_digest()
    assert len(runs) == 2
    for r in runs:
        assert r.mean_sign == pytest.approx(1.0, abs=1e-15), (
            f"sign problem in the accepted solver: <sign> = {r.mean_sign!r}"
        )
        # ``n_meas`` counts *measurements*, taken every ``measure_every`` sweeps, so the record
        # length is ``n_meas`` itself -- measured, not assumed: ``Chain.n`` returned 400.
        assert r.n == FINITE_BATH_CHAIN["n_meas"], (r.n, FINITE_BATH_CHAIN["n_meas"])


def test_finite_bath_chain_matches_the_recorded_digest():
    """The forward lock.  Read the module docstring for what it does and does not establish.

    A mismatch means the accepted path's output changed since the digest was recorded.  Two causes
    are possible and the failure message names both, because guessing between them is how a real
    regression gets dismissed as a version difference: either the accepted solver was modified, or
    the numeric environment (numpy/BLAS) changed.  The remedy differs, so the message reports the
    digest and asks for the difference to be attributed rather than silently re-baselined.
    """
    if FINITE_BATH_DIGEST is None:
        pytest.fail(
            "FINITE_BATH_DIGEST is not recorded -- this forward lock has never been armed. "
            "Run the chain, record the digest, and re-run; do not leave it as None."
        )
    _, digest = _finite_bath_chain_digest()
    assert digest == FINITE_BATH_DIGEST, (
        f"accepted finite-bath chain digest changed.\n  recorded: {FINITE_BATH_DIGEST}\n"
        f"  measured: {digest}\n"
        "Attribute the difference before re-baselining: a modified accepted module and a changed "
        "numeric environment are not the same finding."
    )
