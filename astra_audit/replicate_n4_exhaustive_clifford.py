#!/usr/bin/env python3
"""
Standalone replication of Astra's exhaustive computer-assisted proof of the
4-qubit Universal Clifford (3,3) Conjecture:

    Every 4-qubit Clifford U in C_4 admits a balanced simultaneous Pauli-axis
    GHZ witness (R_0^(1), R_0^(2)) = (3, 3) with at least 6 compatible unsigned
    GHZ stabilizer (Lagrangian) subspaces.

Exact symplectic-decomposition algorithm:
  - Encode F_2^8 as 8-bit integers: bits 0..3 = X part, bits 4..7 = Z part.
  - Symplectic inner product <u, v> = popcount((u_x & v_z) ^ (u_z & v_x)) & 1.
  - A 4-qubit Clifford pulls the 4 output single-site Pauli planes back to a
    decomposition of F_2^8 into 4 mutually orthogonal nondegenerate 2D symplectic
    planes (P0, P1, P2, P3). Conversely, every such decomposition is realized by
    choosing symplectic bases.
  - Number of nondegenerate symplectic planes in F_2^{2d}:
        N_plane(d) = (4^d - 1) * 2^{2d - 1} / 6
    For d = 4, 3, 2: N_plane = 5440, 336, 20.
    Total first-marked decompositions: 5440 * 336 * 20 / 6 = 6,092,800.
  - Group the 5440 choices of P0 by canonical key (sorted multiset of
    single-qubit restrictions of an ordered generating pair, up to local GL(2,F2)
    on each qubit and qubit permutations) -> 24 canonical representatives.
  - For each representative P0, enumerate ALL valid decompositions (P0, P1, P2, P3)
    with P1 < P2 < P3 (by canonical plane ID).
  - Precompute the exact 162 unsigned 4-qubit GHZ Lagrangians and represent each
    test as a bitmask: L is compatible with (P0, P1, P2, P3) iff:
      (1) L contains NO nonzero vector supported on a single plane Pi, AND
      (2) L contains a nonzero vector supported on every pair Pi + Pj (i < j).
"""
import itertools
import time
from collections import Counter

assert __debug__, "Run without Python optimization (-O) so assertions stay enabled."


def symp_ip(u: int, v: int) -> int:
    ux, uz = u & 0xF, (u >> 4) & 0xF
    vx, vz = v & 0xF, (v >> 4) & 0xF
    return ((ux & vz) ^ (uz & vx)).bit_count() & 1


def n_nondeg_planes(d: int) -> int:
    return ((4 ** d - 1) * (2 ** (2 * d - 1))) // 6


def plane_key(a: int, b: int):
    """Canonical invariant of a symplectic plane P = span(a, b) under input
    local symplectic transformations (Sp(2,F2)^4) and qubit permutations (S4).
    At each qubit i, the pair of 2-bit local Paulis (a_i, b_i) spans a subspace
    of F_2^2 of dimension 0 (00), 1 (one nonzero vector), or 2 (full plane).
    More concretely, local Sp(2,F2) acts transitively on nonzero vectors and
    on ordered bases; taking the minimum over all 6 ordered bases (a', b') of P
    of the sorted multiset of local invariants gives a strictly sound equivalence key!
    """
    # For a fixed ordered pair (a, b), compute a local Sp(2,F2)^4 invariant per qubit:
    # 0 if both I; 1 if span is 1D; 2 if span is 2D.
    # For finer splitting, also record the exact orbit of (a_i, b_i) under GL(2,F2):
    # (0,0)->0, (0,nz)->1, (nz,0)->2, (nz,same)->3, (nz,indep)->4.
    bases = ((a, b), (a, a ^ b), (b, a), (b, a ^ b), (a ^ b, a), (a ^ b, b))
    best = None
    for x, y in bases:
        sigs = []
        for i in range(4):
            xi = ((x >> i) & 1) | (((x >> (i + 4)) & 1) << 1)
            yi = ((y >> i) & 1) | (((y >> (i + 4)) & 1) << 1)
            if xi == 0 and yi == 0:
                sigs.append(0)
            elif xi == 0:
                sigs.append(1)
            elif yi == 0:
                sigs.append(2)
            elif xi == yi:
                sigs.append(3)
            else:
                sigs.append(4)
        sigs.sort()
        t = tuple(sigs)
        if best is None or t < best:
            best = t
    return best


def build_all_planes():
    """Return list of all 5440 nondegenerate symplectic planes as frozenset of 3 nonzero ints."""
    planes = {}
    for a in range(1, 256):
        for b in range(a + 1, 256):
            if symp_ip(a, b) == 1:
                c = a ^ b
                p = (min(a, b, c), sorted((a, b, c))[1], max(a, b, c))
                if p not in planes:
                    planes[p] = (a, b)
    assert len(planes) == n_nondeg_planes(4) == 5440, len(planes)
    plane_list = sorted(planes.keys())
    return plane_list


def build_ghz_lagrangians():
    """Return the exact 162 unsigned 4-qubit GHZ Lagrangian subspaces.
    Each GHZ Lagrangian is determined by:
      - local Pauli axis A_i in {X, Y, Z} at each qubit i = 0..3 (3^4 = 81 choices),
      - perpendicular flip axis B_i in {X,Y,Z}\\{A_i} (2 choices each -> 2^4 = 16,
        divided by 8 even-flip changes within the same subspace -> 2 distinct choices:
        either even or odd parity in the stabilizer, wait: A_0 A_1, A_0 A_2, A_0 A_3
        form a 3D subspace; the 4th generator is B_0 B_1 B_2 B_3, and changing any
        single B_i to C_i = A_i B_i multiplies the generator by A_i, which changes the
        parity of A_i; multiplying an even number of B_i's stays in the SAME coset,
        while multiplying an odd number gives the OTHER coset!).
    Total: 3^4 * 2 = 162 distinct unsigned Lagrangian subspaces.
    """
    # Local Paulis in 2-bit encoding (x_bit, z_bit): X=1, Z=2, Y=3
    paulis = (1, 2, 3)
    lags = set()

    def vec_from_local(locs):
        x = 0
        z = 0
        for i, p in enumerate(locs):
            if p & 1:
                x |= 1 << i
            if p & 2:
                z |= 1 << i
        return x | (z << 4)

    for axes in itertools.product(paulis, repeat=4):
        g0 = vec_from_local((axes[0], axes[1], 0, 0))
        g1 = vec_from_local((axes[0], 0, axes[2], 0))
        g2 = vec_from_local((axes[0], 0, 0, axes[3]))
        # Choose a base perpendicular vector B_i != A_i
        base_b = [next(p for p in paulis if p != axes[i]) for i in range(4)]
        # Coset 0: base_b; Coset 1: flip qubit 0 to the other perp Pauli
        alt_b = list(base_b)
        alt_b[0] = next(p for p in paulis if p != axes[0] and p != base_b[0])
        for bvec in (base_b, alt_b):
            g3 = vec_from_local(bvec)
            # Build all 15 nonzero vectors of span(g0, g1, g2, g3)
            gens = (g0, g1, g2, g3)
            vecs = set()
            for mask in range(1, 16):
                v = 0
                for k in range(4):
                    if (mask >> k) & 1:
                        v ^= gens[k]
                vecs.add(v)
            # Assert isotropic (all pairwise symplectic IP == 0)
            vl = sorted(vecs)
            for i in range(len(vl)):
                for j in range(i + 1, len(vl)):
                    assert symp_ip(vl[i], vl[j]) == 0
            assert len(vl) == 15
            lags.add(frozenset(vl))
    assert len(lags) == 162, len(lags)
    return sorted(lags, key=lambda s: tuple(sorted(s)))


def main():
    t0 = time.perf_counter()
    plane_list = build_all_planes()
    plane_id = {p: idx for idx, p in enumerate(plane_list)}
    n_planes = len(plane_list)
    print(f"Built {n_planes} nondegenerate symplectic planes in F_2^8 ({time.perf_counter()-t0:.2f}s)")

    # Group planes by canonical key
    groups = {}
    for idx, p in enumerate(plane_list):
        k = plane_key(p[0], p[1])
        groups.setdefault(k, []).append(idx)
    print(f"Canonical first-plane representative keys: {len(groups)}")
    assert sum(len(v) for v in groups.values()) == 5440

    # Build 162 GHZ Lagrangians and bitmask membership per nonzero vector v in 1..255
    ghz_lags = build_ghz_lagrangians()
    n_lags = len(ghz_lags)
    assert n_lags == 162
    full_mask = (1 << n_lags) - 1

    # For each nonzero vector v, bitmask of GHZ Lagrangians containing v
    vec_to_lag = [0] * 256
    for li, lag in enumerate(ghz_lags):
        bit = 1 << li
        for v in lag:
            vec_to_lag[v] |= bit

    # For each plane P, bitmask of GHZ Lagrangians containing a nonzero vector in P
    plane_has_vec = [0] * n_planes
    # For each plane P, precompute orthogonality mask (planes orthogonal to P)
    # Use Python list of orthogonal plane indices (only 336 per plane!)
    # Also precompute vector-tuple for fast pair mask computation.
    for pi, p in enumerate(plane_list):
        plane_has_vec[pi] = vec_to_lag[p[0]] | vec_to_lag[p[1]] | vec_to_lag[p[2]]

    def pair_has_vec(pa_idx: int, pb_idx: int) -> int:
        """Bitmask of GHZ Lagrangians containing a nonzero vector in P_a + P_b.
        Vectors strictly in P_a or P_b are already ruled out by the singleton filter,
        so we only need the 9 cross sums {u ^ v : u in P_a, v in P_b}!
        """
        a0, a1, a2 = plane_list[pa_idx]
        b0, b1, b2 = plane_list[pb_idx]
        return (
            vec_to_lag[a0 ^ b0] | vec_to_lag[a0 ^ b1] | vec_to_lag[a0 ^ b2]
            | vec_to_lag[a1 ^ b0] | vec_to_lag[a1 ^ b1] | vec_to_lag[a1 ^ b2]
            | vec_to_lag[a2 ^ b0] | vec_to_lag[a2 ^ b1] | vec_to_lag[a2 ^ b2]
        )

    # Precompute orthogonal adjacency using bitmasks of size 5440 for instant intersection!
    ortho_mask = [0] * n_planes
    for i in range(n_planes):
        a0, a1, _ = plane_list[i]
        m = 0
        # Only need j > i and copy symmetrically
        for j in range(i + 1, n_planes):
            b0, b1, _ = plane_list[j]
            if (
                symp_ip(a0, b0) == 0
                and symp_ip(a0, b1) == 0
                and symp_ip(a1, b0) == 0
                and symp_ip(a1, b1) == 0
            ):
                m |= 1 << j
        ortho_mask[i] |= m
        tmp = m
        while tmp:
            lsb = tmp & -tmp
            j = lsb.bit_length() - 1
            ortho_mask[j] |= 1 << i
            tmp ^= lsb

    for i in range(n_planes):
        assert ortho_mask[i].bit_count() == n_nondeg_planes(3) == 336

    print(f"Precomputed orthogonality graph ({time.perf_counter()-t0:.2f}s). Enumerating all representatives...")

    total_weighted = 0
    min_compat = 10**9
    compat_hist = Counter()
    counterexamples = 0

    for ki, (key, members) in enumerate(sorted(groups.items()), 1):
        weight = len(members)
        p0 = members[0]
        # Candidate planes orthogonal to p0 (exactly 336)
        o0 = ortho_mask[p0]
        cands = []
        tmp = o0
        while tmp:
            lsb = tmp & -tmp
            cands.append(lsb.bit_length() - 1)
            tmp ^= lsb
        assert len(cands) == 336

        # Precompute pair masks (p0, pi) and singleton-allowed masks for all candidates
        no_sing_0 = full_mask ^ plane_has_vec[p0]
        pair_0 = {}
        allowed_after_0 = {}
        for pi in cands:
            allowed_after_0[pi] = no_sing_0 & ~plane_has_vec[pi]
            pair_0[pi] = pair_has_vec(p0, pi)

        # Precompute orthogonal lists within cands (strictly increasing index p1 < p2 < p3)
        sub_ortho = {}
        for pi in cands:
            sub_ortho[pi] = ortho_mask[pi] & o0

        local_count = 0
        local_min = 10**9
        # Pair mask cache for pairs (p1, p2) inside this representative
        pair_cache = {}
        for idx1, p1 in enumerate(cands):
            mask1 = allowed_after_0[p1] & pair_0[p1]
            # Restrict p2 > p1 orthogonal to both p0 and p1 (exactly 20 total p2,p3 per p1)
            o01 = sub_ortho[p1]
            # Iterate over p2 > p1 in o01
            t2 = o01 >> (p1 + 1)
            shift = p1 + 1
            while t2:
                lsb2 = t2 & -t2
                p2 = lsb2.bit_length() - 1 + shift
                t2 ^= lsb2
                # The unique remaining orthogonal plane p3 > p2
                o012 = o01 & ortho_mask[p2]
                assert o012.bit_count() == 1
                p3 = o012.bit_length() - 1
                if p3 <= p2:
                    continue
                local_count += 1
                # Compute surviving GHZ Lagrangian mask
                surv = mask1 & ~plane_has_vec[p2] & ~plane_has_vec[p3]
                if surv:
                    surv &= pair_0[p2] & pair_0[p3]
                if surv:
                    k12 = (p1, p2)
                    pm12 = pair_cache.get(k12)
                    if pm12 is None:
                        pm12 = pair_has_vec(p1, p2)
                        pair_cache[k12] = pm12
                    surv &= pm12
                if surv:
                    k13 = (p1, p3)
                    pm13 = pair_cache.get(k13)
                    if pm13 is None:
                        pm13 = pair_has_vec(p1, p3)
                        pair_cache[k13] = pm13
                    surv &= pm13
                if surv:
                    k23 = (p2, p3)
                    pm23 = pair_cache.get(k23)
                    if pm23 is None:
                        pm23 = pair_has_vec(p2, p3)
                        pair_cache[k23] = pm23
                    surv &= pm23
                cnt = surv.bit_count()
                if cnt == 0:
                    counterexamples += 1
                if cnt < local_min:
                    local_min = cnt
                compat_hist[cnt] += weight

        expected_local = (336 * 20) // 6
        assert local_count == expected_local, (local_count, expected_local)
        total_weighted += weight * local_count
        min_compat = min(min_compat, local_min)
        print(
            f"  Key {ki:2d}/{len(groups)}: weight={weight:4d}, "
            f"decomps={local_count}, min_compat={local_min:2d}"
        )

    expected_total = (5440 * 336 * 20) // 6
    assert total_weighted == expected_total == 6_092_800, (total_weighted, expected_total)
    assert counterexamples == 0, f"FOUND {counterexamples} COUNTEREXAMPLES!"
    assert min_compat == 6, f"Expected min_compat=6, got {min_compat}"

    print("\n=== EXHAUSTIVE 4-QUBIT CLIFFORD PROOF REPLICATED ===")
    print(f"Total weighted first-marked decompositions: {total_weighted:,} == {expected_total:,}")
    print(f"Minimum compatible unsigned GHZ Lagrangians: {min_compat}")
    print(f"Counterexamples found: {counterexamples}")
    print(f"Elapsed: {time.perf_counter() - t0:.2f}s")
    print("Top histogram entries (compat_count: weighted_decomps):")
    for c in sorted(compat_hist)[:10]:
        print(f"  {c:2d}: {compat_hist[c]:,}")


if __name__ == "__main__":
    main()
