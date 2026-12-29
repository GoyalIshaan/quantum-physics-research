# Prior-Art & Novelty Assessment — Option A (Paper 6)

**Date:** 2026-12-30  
**Scope:** Targeted web/arXiv prior-art check for **Option A: Universal Factorization Exclusivity & Preferred-Space Selection** (`OPTION_A_MASTER_SYNTHESIS.md`).  
**Honest caveat:** This is an initial web-search survey, not an exhaustive journal-by-journal systematic review. Every cited paper's exact claims should be read directly before finalizing Paper 6's bibliography.

---

## 1. The Closest Existing Papers (What You MUST Cite!)

1. **Carroll & Singh (2021), *Quantum Mereology: Factorizing Hilbert Space into Subsystems with Quasi-Classical Dynamics*** (arXiv)
   - *What they did:* Formulated **quantum mereology** — deriving a preferred tensor-product factorization ("system vs. environment") from the global Hamiltonian $H$ alone by searching for quasi-classical dynamics and minimal entanglement growth (building on Zurek's predictability sieve).
   - *How our work differs:* Carroll & Singh study *dynamical selection from $H$* via entanglement growth. We prove **information-theoretic exclusivity bounds** on *Quantum Darwinism / singleton Holevo redundancy* $c_1(\psi) + c_2(\psi)$ across **two incompatible factorizations** simultaneously.

2. **Zanardi, Dallas, Andreadakis & Lloyd — *Operational Quantum Mereology and Minimal Scrambling*** (and *Mereological Quantum Phase Transitions*)
   - *What they did:* Formulated operational mereology using generalized tensor product structures (gTPS) and minimal information scrambling; identified sharp mereological phase transitions as Hamiltonian parameters vary.
   - *How our work differs:* We do not minimize scrambling; we prove **hard ceilings on simultaneous classical records** across two unitarily related factorizations (both for arbitrary Haar-random $U$ and exact Clifford/graph-state $U$), plus exact finite-size phase onset ($n=4 \to n=5$).

3. **Loizeau & Sels — *Quantum Mereology and Subsystems from the Spectrum***
   - *What they did:* Top-down emergence of subsystems directly from the spectrum of a global Hamiltonian.
   - *How our work differs:* Different observable and goal (thermodynamic/spectral emergence vs. two-frame redundant-record exclusivity).

4. **Brandão, Piani & Horodecki (2015), *Generic emergence of classical features in quantum Darwinism***, *Nature Communications* 6, 7908 (arXiv:1310.8640)
   - *What they did:* Showed that generic quantum *channels* (from a fixed system to many environment fragments) naturally exhibit objective classical features / Quantum Darwinism.
   - *How our work differs:* They ask whether classicality is generic in **one** fixed factorization; we prove that **two** incompatible generic factorizations *cannot* both host high classicality for the same state ($\max_\psi(c_1+c_2)\le 1 + O(\log n/n)$).

5. **Standard Known Mathematical Ingredients (To Cite, Not Claim as New):**
   - **Zurek** — Quantum Darwinism & predictability sieve; **Korbicz et al.** — Spectrum Broadcast Structures (SBS).
   - **Holevo bound**, **Golden–Thompson inequality**, **Maassen–Uffink entropic uncertainty relation**, **Jain & Nayak (arXiv:quant-ph/0603278)** — binary accessible vs. Holevo information.
   - **Symplectic representation of the Clifford group / Witt's theorem / isotropic subspaces over $\mathbb{F}_2$** and **graph states**.
   - **Lubkin's purity formula / 2-design averages & Lévy's lemma** for Haar concentration.

---

## 2. Preliminary Novelty Scorecard (What Appears Genuinely New!)

| Result in Option A | Prior-Art Overlap | Preliminary Novelty |
|---|---|---|
| **Sharp Haar Holevo One-World Theorem** ($1 \le \max_\psi(c_1+c_2) \le 1 + \frac{2\log_2 n+O(1)}{m}$ via Golden–Thompson on regularized conditional-log operators) | **No direct match found** in this survey (distinct from Brandão–Piani–Horodecki's single-frame channel result and from mereology papers). | **HIGH (Flagship Theorem!)** |
| **Exact $n=4$ Universal Clifford $(3,3)$ Classification** (exhaustive `6,092,800` weighted decompositions, min 6 compatible GHZ Lagrangians, 0 counterexamples) | **No direct match found** in this survey (symplectic tools are standard; this exact two-frame GHZ compatibility theorem appears new). | **HIGH** |
| **Universal Graph-State Non-Exclusivity** (every $C U_G D$ attains $(m,m)$ for all $n$) + **Isotropic Intersection Bound** ($R_0^{(1)}+R_0^{(2)}\le n+\kappa(U)$) + **Random Clifford One-World** ($\to 1$ for all pure states with Pauli checks) | **No direct match found** for this exact two-frame Quantum Darwinism formulation. | **HIGH** |
| **Universal Dual-Ising Exclusivity Ceiling** ($C_0'=2(9+4\sqrt{2})$) & **Window-Packing Ceiling** | Builds on known single-site / stability inequalities; exact cross-frame formulation appears new. | **MEDIUM–HIGH** |
| **2-Design $2^{-n}$ Suppression & $H_{\rm star}$ Dynamical Separation** ($\overline{c}_1 = 2 - 1/\ln 2$ vs. $\le 21.64\cdot 2^{-n}$) | **Moderate overlap** in spirit with known Haar/2-design decoupling & Quantum Darwinism suppression of random bases; clean exact corollary tying into the framework. | **MEDIUM (supporting result)** |

---

## 3. Recommended Framing for Paper 6
- **Position directly as the *information-theoretic exclusivity complement* to Quantum Mereology** (Carroll–Singh, Zanardi et al.) and **Generic Quantum Darwinism** (Brandão–Piani–Horodecki):
  - *Existing literature asks:* "How do we find a preferred factorization?" or "Does classical objectivity emerge generically in a fixed factorization?"
  - *Our paper proves:* "Incompatible generic factorizations *mathematically exclude* each other from hosting objective classical records ($\max_\psi(c_1+c_2) \to 1$), with exact finite-size phase onset at $n=5$ for Cliffords and exact non-exclusivity for all graph states."
- **Before claiming priority publicly:** Do a focused read-through of the full PDFs of Carroll–Singh, Zanardi et al., and Brandão–Piani–Horodecki, plus a quick check of recent (2023–2026) Quantum Darwinism & Quantum Reference Frame (QRF) papers on arXiv.
