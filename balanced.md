# Sectors with |N_↑ - N_↓| <= 1: the exponent 1/4 for T >= 0.245

This text extends `proof.md` to sectors in which N_↑ and N_↓ are both fixed and differ by at most 1. It uses the certificates of `proof.md` (`cert/a`, verified at T* = 0.245) and no new ones. Adapted directly from issue #6249 (`wjw12/openrsi-hubbard-public`, `H06-pair-decay-temperature/balanced.md`). Notation and the numbers of sections, equations and theorems are those of `proof.md`. Section 6 of `proof.md` covers all sectors with a second set of certificates. This text is an independent proof for the sectors named, from the certificates of Section 4 alone.

**Theorem B.** Let T* = 0.245. There are C and η > 1/4 (the η of the theorem in `proof.md`) such that for all T >= T*, all even L, all i, j and all (N_↑, N_↓) with |N_↑ - N_↓| <= 1, |<Δ†_iΔ_j>| <= C(1+|i-j|)^{-η} in the Gibbs state of H on the sector (N_↑, N_↓). C does not depend on L, on T or on the particle numbers. As in Section 5, C exists by compactness and has no value.

For example, at hole doping 1/8 and L a multiple of 4 this is the sector N_↑ = N_↓ = 7L²/16. For odd N it covers both sectors with |N_↑ - N_↓| = 1.

**Idea.** H_b commutes with spin rotations. Every multiplet of total spin S has exactly one state in the sector, so the sector trace weighs a multiplet with 1, the trace over all S_z with 2S+1. A weight that is close to 1/(2S+1) for large S and varies slowly with S changes the local inequalities by an arbitrarily small amount, and it compares with the sector trace within a constant factor.

## 1. The weight

Fix N. Let m = 0 for even N and m = 1/2 for odd N. By spin flip it is enough to treat the sector N_↑ - N_↓ = 2m. Let 𝓗_N be the space of N particles (all S_z), Ŝ >= 0 the operator with Ŝ(Ŝ+1) = total spin squared, and for a number K >= 1

    g_K(Ŝ) = K/(2Ŝ + K).

H, A, Rad, W and S of Section 1 are spin symmetric: they are built from K_b, n_x, n_x↑n_x↓ and B_μ. So they commute with Ŝ and with S_z. Let M be spin symmetric and neutral. On the states of total spin S it acts as M_S ⊗ 1, with 1 on the 2S+1 values of S_z, so its trace there is 2S+1 times its trace over the states with S_z = m; exactly one value S_z = m occurs for every S, because S - m is an integer >= 0. Suppose that Tr M_S >= 0 for every S. This holds for M = e^{-βS}, e^{-βH}, e^{-βH_0} and all other exponentials used here, which are positive. As 1 <= (2S+1)K/(2S+K) <= K for all S >= 0,

    Tr_{N,m} M <= Tr_N g_K(Ŝ) M <= K Tr_{N,m} M.                                                                 (B1)

## 2. The rotation

(1) of Section 1 holds in the sector. With (B1) for M = e^{-βS} and M = e^{-βH}

    |Tr_{N,m} Δ†_xΔ_y e^{-βH}| <= 2 (R/a_0)^{-4q} Tr_N g_K(Ŝ)e^{-βS},      Tr_N g_K(Ŝ)e^{-βH} <= K Tr_{N,m} e^{-βH}.

So it is enough to bound Tr_N g_K(Ŝ)e^{-βS} / Tr_N g_K(Ŝ)e^{-βH} for one fixed K, by the power of R/a_0 that Section 1 finds. Let <.>_{b,N,K} be the state with density matrix proportional to g_K(Ŝ)e^{-βH_b} on 𝓗_N. As g_K(Ŝ) commutes with H_b and S, it is e^{-β H'} with H' = H_b - T ln g_K(Ŝ), and

- S = H_1 + O(1) gives Tr_N g_K e^{-βS} <= O(1) Tr_N g_K e^{-βH_1};
- (4) holds with <.>_{b,N,K}, and <[W,H_b]>_{b,N,K} = 0 because the state commutes with H_b, so the term with [W,H] is O(1) as before;
- the angular part: the Proposition of Section 2 holds in the sector (N_↑,N_↓), so by (B1) Tr_N g_K e^{-βH_0} <= K Tr_{N,m} e^{-βH_0} <= K C(λ_0) Tr_{N,m} e^{-βH} <= K C(λ_0) Tr_N g_K e^{-βH}.

For T >= 0.319 the first part of (5) is an operator inequality, so it holds in this state, and any K, for example K = 1, will do. (There the argument of `proof.md` also works in every sector (N_↑, N_↓) without this step.) For T* <= T <= 0.319 the theorem follows with q = λ/8 from

**Theorem F'.** There are K and C' such that for all T in [T*, 0.319], 0 < q <= 1, 0 <= b <= 1, even L, all N and all x, y with r >= 8a_0:  <Rad>_{b,N,K} <= κ̃(T) Σ_iw_i + C'.

## 3. Proof of Theorem F'

Suppose it is false. Then for every k = 1, 2, ... it fails for K = k and C' = k: there are parameters with <Rad>_{b_k,N_k,K=k} > κ̃(T_k)W_k + k. Define ω as in Step 1 of Section 5 from these states. We show (T), (E) and (E') for ω. After that the proof of Theorem F uses only these three properties and ω(Q) >= κ̃(T), and it applies word for word.

(T) is clear. For (E) and (E') apply Lemma 1, and its scalar form, to the Hamiltonian H' = H_b - T ln g_K(Ŝ) on 𝓗_N. The only new term on the left side is -T<B†[ln g_K(Ŝ), B]>.

**Lemma B.** Let B be a neutral local operator, a polynomial in the c†, c of degree at most D. Then ‖[ln g_K(Ŝ), B]‖ <= (D+1)(D/K)‖B‖ on 𝓗_N, for all N and L.

*Proof.* c†_xσ and c_xσ are components of spinors, so B is a sum of tensor operators of rank at most D/2. With P_S the projection on total spin S, P_{S'}BP_S = 0 unless |S'-S| <= D/2. For neutral B, S' - S = δ is an integer. So [ln g_K(Ŝ), B] = Σ_δ Σ_S (ln g_K(S+δ) - ln g_K(S)) P_{S+δ}BP_S, a sum over at most D+1 values of δ. For fixed δ the terms with different S have orthogonal ranges and orthogonal supports, so the norm of the sum over S is at most ‖B‖ max_S |ln(2S+K) - ln(2S+2δ+K)| <= ‖B‖·2|δ|/K <= ‖B‖ D/K, as both arguments are at least K. ∎

So the new term is at most T(D+1)(D/K)‖B‖² for the translated operators τ_iB, uniformly in i, N and L. It tends to zero, because K = k → ∞. The replacement of H_b by H is as in Step 1. So (E) and (E') hold for ω, for all B, B_1..B_n in 𝒜 and all real x. ∎

## Remarks

- Nothing is assumed about the distribution of the total spin. In particular it is not needed that small total spin is rare.
- In ω the operators B may change S_z. That is why one chemical potential serves both spins (Step 4), as at fixed N.
- |N_↑ - N_↓| = 2m > 1: the sector contains only S >= m. For bounded m, (B1) becomes Tr_{N,m}M <= Tr_N g_K M <= K Tr_{N,m_0}M with m_0 = 0 or 1/2, so one needs in addition Tr_{N,m_0}e^{-βH} <= C_m Tr_{N,m}e^{-βH}. This is not proved here. For m of the order L² the weight of the multiplets with S >= m has an edge, which acts like a field, and the argument does not apply. For these sectors Section 6 of `proof.md` uses certificates with two chemical potentials, one for each spin. #6492 closes the step from bounded m to m <= εL² in another way, by a comparison of partition functions.
