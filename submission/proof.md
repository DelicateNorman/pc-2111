---
title: "No computable faithful lower bound for the entanglement cost of general NLQC channels"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-2111"
---

# Result and model

**The answer is negative.** Even among bipartite channels given by rational Choi matrices and admitting finite-cost exact protocols, no uniform algorithm can accept all instances with $E\ge 1/32$ bits and never accept an instance with $E=0$. On zero instances the algorithm is allowed to run forever. The local dimensions are finite and variable.

In particular there is no computable $0\le L(\mathcal N)\le E(\mathcal N)$ positive whenever $E(\mathcal N)>0$. Given a procedure computing $L$ to absolute error $2^{-n}$, accept as soon as an approximation exceeds $2^{-n}$. This would give the forbidden algorithm. The same argument rules out a uniformly lower semicomputable faithful bound. No uniform quantitative relation between $L$ and $E$ is assumed.

We use the exact one-round model of [PC-2111](https://openrsi.foundation/openrsi-physics/commons/p/PC-002111/) and [1, Fig. 3, Def. 10 and Eq. (40)]. Alice and Bob start with a finite-dimensional shared resource. Each applies a local encoder to its input and resource share, retaining one system and sending the other. After simultaneous exchange they recover locally. Only the entanglement of formation of the **initial** shared resource is charged. The cost $E$ is the infimum over exact protocols, using base-two entropy. The result concerns general channels and leaves the faithful bounds for unitaries [1] intact.

**Input representation and related work.** Each real and imaginary component of a Choi entry may be supplied as an exact integer numerator and positive integer denominator. The algorithm can test exact equality and inspect the entire finite description. Qian [3, §§1, 3, 5] excludes a faithful bound from arbitrary-precision real input using a discontinuity at fixed dimensions. That proof explicitly leaves exact symbolic inputs aside. Both constructions use identity tests to constrain outgoing messages. Here the two-question branch outputs a classical correlation table. We bound its distance to quantum correlations and use a halting-game reduction, with no continuity requirement on the finite descriptions.

# A channel testing the outgoing messages

Let $X,Y$ be finite nonempty question sets and $A,B$ finite nonempty answer sets. Let $p(a,b|x,y)$ be any conditional distribution. Define $\mathcal N_p$ with Alice's input $\mathbb C|\bot\rangle\oplus\mathbb C^X$ and Bob's input $\mathbb C|\bot\rangle\oplus\mathbb C^Y$. Their output spaces are the corresponding input spaces with new orthogonal answer spaces $\mathbb C^A,\mathbb C^B$ appended. First project each input onto its two sectors, test ($\bot$) or question, forgetting coherence between sectors.

* If either sector is test, return each projected input to its owner, preserving **all** coherence inside the question sector.
* If both sectors are question, measure both in their labeled bases and output classical answer labels distributed by $p$.

These are channel operations on arbitrary inputs, including inputs entangled with a reference. On input matrix units every coefficient of the map is $0$, $1$ or an entry of $p$. Thus rational tables give effectively constructible rational Choi matrices.

Let $C_q$ denote the finite-dimensional bipartite quantum correlations for this scenario, obtained by local measurements on a shared state without communication. Write $C_{qa}=\overline{C_q}$ and
$$
 D(p,r)=\max_{x,y}\frac12\sum_{a,b}|p(a,b|x,y)-r(a,b|x,y)|.
$$
We prove
$$
 \begin{aligned}
 &p\in C_q\quad\Longrightarrow\quad E(\mathcal N_p)=0,\\
 &\frac{D(p,C_{qa})^2}{2\ln 2}\le E(\mathcal N_p)
       \le \log_2 |X|+\log_2 |Y|.
 \end{aligned} \tag{1}
$$

**Zero cost.** Both players project onto the sectors and exchange the sector flags. In the same exchange Alice sends Bob his half of a quantum strategy state she prepared locally. They keep their question inputs intact until they know both flags. In a test branch they return the inputs. In the two-question branch they measure the questions and use the strategy. This uses no initial shared entanglement.

**Finite cost for every table.** Identify $X$ with a cyclic group of size $m=|X|$. Share $m^{-1/2}\sum_r |r,r\rangle$ in registers $L,R$, and an independent analogous pair for $Y$. The following instructions concern the $X$ pair. Alice, on her question sector, adds $x$ coherently to $L$ controlled by her input and sends $L$, retaining the input. On her test sector she sends $L$ unchanged. Simultaneously, Bob sends $R$ to Alice on his test sector and keeps it on his question sector. Fixed-size messages can use dummy padding. Use the reverse directions for the $Y$ pair and send the sector flags in this same exchange.

When Alice has a question and Bob tests, Alice adds her question coherently to the received $R$. The joint state of the pair is then proportional to $\sum_r |r+x,r+x\rangle$, independent of $x$, restoring the input with all its coherence. The opposite test case is symmetric. When both have questions, Bob can read $x$ by the difference of the pair he holds and Alice can read $y$. They measure their own questions as well. The two parties now know both classical labels and can sample $p$ using a shared finite random table of answer pairs, one entry per question pair. Such a table can be shared with a separable classical state. This proves the upper bound.

# A quantitative converse for the test channel

Take any exact protocol and any finite pure decomposition $\{w_i,|\psi_i\rangle\}$ of its resource, omitting zero weights. Write $\rho_i,\sigma_i$ for the reduced states and $S_i$ for their entropy. Each component still implements Alice's exact identity embedding on her question space when Bob tests. Indeed its average channel to Alice on that input slice has a rank-one normalized Choi state. Every component is trace preserving, so each has that same Choi state. The other direction holds as well.

For clarity, write $K_A,K_B$ for retained registers and $M_A,M_B$ for the messages sent by Alice and Bob respectively. In component $i$, the reduced state of $M_A$ after encoding is independent of Alice's question $x$. To see this, entangle her question maximally with a reference and set Bob's input to test. After Alice's recovery the reference and her output are in their pure maximally entangled state. Consequently the reference is decoupled from $M_A$, which can be kept untouched by delaying Bob's recovery. Alice's recovery cannot change the reference and $M_A$ joint marginal. Taking diagonal blocks of that marginal in the reference basis proves the assertion. Bob's choice of local input cannot affect the marginal of $M_A$ before recovery, by the simultaneous exchange structure. Similarly $M_B$ has a state independent of $y$.

Replace component $|\psi_i\rangle$ by $\rho_i\otimes\sigma_i$. The two outgoing marginals remain unchanged because each encoder uses only the local resource marginal. Consider now the two-question branch with basis inputs $x,y$. After encoding and before exchanging, the two sides are in a product state. Purifying locally and keeping local environments, write it as
$$
 |\alpha_x\rangle_{K_A M_A}\otimes |\beta_y\rangle_{K_B M_B}.
$$
The retained registers include the purifications. All $\alpha_x$ purify the same state on $M_A$, so by Schmidt decomposition they are obtained from a fixed $\alpha_{x_0}$ by unitaries on $K_A$ depending on $x$. Likewise the $\beta_y$ come from $\beta_{y_0}$ by unitaries on $K_B$. Thus one can prepare the **fixed** product of the two reference vectors, distribute its registers in their post-exchange grouping $(K_A M_B):(K_B M_A)$, and then perform these input-dependent unitaries locally, followed by the local recoveries. Read the answer registers, sending any invalid label to a fixed default answer on that side. No postselection is used. This produces a quantum correlation $r_i$ without communication.

The argument uses finite local registers. If arbitrarily large Hilbert spaces are allowed even within a protocol, one may instead use local partial isometries on the Schmidt supports, extended to channels on the rest. Truncating the fixed shared vector in its Schmidt expansion and compressing the resulting local POVMs to those finite supports yields $r_i\in C_{qa}$, which suffices below.

Put $r=\sum_i w_i r_i\in C_{qa}$ by convexity, using classical shared flags. Reading the original protocol in the same way gives exactly $p$ after averaging the components. Contractivity of trace distance therefore gives
$$
 D(p,r)\le\sum_i w_i\,\frac12\big\||\psi_i\rangle\langle\psi_i|-\rho_i\otimes\sigma_i\big\|_1.
$$
For one component with nonzero Schmidt probabilities $s_j$ the overlap with its product of marginals is $\sum_j s_j^3\ge2^{-2S_i}$ by weighted arithmetic-geometric mean. The trace distance from a pure state to any density matrix is at most the square root of one minus their overlap. This follows by decomposing the density matrix into pure states and applying convexity of trace distance and concavity of the square root to the pure-pair formula. Thus
$$
 D(p,C_{qa})\le\sum_i w_i\sqrt{1-2^{-2S_i}}
 \le\sqrt{2\ln 2\sum_i w_i S_i}.
$$
Take the infimum first over pure decompositions and then over exact implementations to prove (1). Neither infimum need be attained.

# A finite rational list

We use the halting-game reduction in Ji, Natarajan, Vidick, Wright and Yuen [2, Theorem 12.6]. From a machine one effectively obtains a finite two-player nonlocal game $G$ whose entangled value is one if the machine halts on blank input and at most $1/2$ otherwise. The game can be expanded into a finite rational score table by enumerating the sampler seeds and the answer strings and evaluating the decider [2, §5 and §12.2]. Only computability matters here. Write $g(p)$ for the winning probability, so $|g(p)-g(r)|\le D(p,r)$.

We need a finite list that contains an **exactly quantum rational** table in the high-value case. Merely approximating a quantum strategy by an arbitrary rational table would not give zero cost.

Enumerate all $m=|A|^{|X|}|B|^{|Y|}$ deterministic local behaviors $v_j$, and let $u=m^{-1}\sum_j v_j$. These behaviors affinely span the normalized nonsignaling tables. Indeed take a default answer on each side. Coordinates are the one-party probabilities for nondefault answers and the joint probabilities for two nondefault answers, as the remaining entries follow by subtraction. Relative to the all-default behavior, switching one answer at one question gives the corresponding one-party coordinate direction. Switching on both sides and subtracting the two single switches with the default added back gives a joint coordinate direction.

Set $K=64m^2$. Form the finite list of all normalized nonsignaling behaviors with entries in $\{0,1/K,\ldots,1\}$ and score at least $3/4$. If the value is one, take $q\in C_q$ scoring above $7/8$ and set $h=(15q+u)/16$. Write $h=\sum_j t_j v_j$ with real coefficients of sum one, allowing negative coefficients. Round the first $m-1$ coefficients down to multiples of $1/K$ and set the last so the sum stays one. The changes $\Delta_j$ satisfy $\Delta_j\ge-1/K$ and $\sum_j|\Delta_j|\le 2(m-1)/K$. Hence
$$
 p'=h+\sum_j\Delta_j v_j
    =\frac{15}{16}q+\sum_j\left(\frac1{16m}+\Delta_j\right)v_j
$$
is a convex combination of finite-dimensional quantum behaviors. Its entries are multiples of $1/K$ by the rounded affine expansion, and
$$
 g(p')\ge\frac{15}{16}\frac78-\frac{2(m-1)}{K}>\frac34.
$$
Thus the list contains a table with $E(\mathcal N_{p'})=0$. This is an existence proof inside an effectively enumerable finite list. No unknown strategy or real coefficient is needed to generate the list.

If the value is at most $1/2$, every table on the list has $D(p,C_{qa})\ge1/4$ by the score bound and continuity. By (1) each associated channel has cost at least $1/(32\ln 2)>1/32$ bits.

# Undecidability

Suppose the algorithm in the statement exists. Compute the list for a given machine and run the algorithm on all its channels in parallel, accepting when all runs accept, including immediately for the empty list. If the machine does not halt, every run accepts. If the machine halts, at least one run never accepts. This would semidecide nonhalting, impossible since halting is already semidecidable and the halting problem is undecidable.

The reduction uses channels with explicitly bounded finite costs and rational data. It leaves room for computable bounds on restricted families, and for faithful quantities without a uniform procedure to certify their positivity.

# References

1. A. Hasegawa and A. May, [Scrambling leads to entanglement cost in NLQC](https://arxiv.org/abs/2611.23378v1), Fig. 3, Def. 10, Eq. (40) and §6.
2. Z. Ji, A. Natarajan, T. Vidick, J. Wright and H. Yuen, [MIP* = RE](https://arxiv.org/abs/2001.04383v4), §5 and Theorem 12.6.
3. Q. Qian, [submission 9200](https://github.com/OpenRSI-Foundation/physics-commons/issues/9200), [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/bbe9f46e756f91d4a4f62df8e51b51d4c694c190/problems/PC-002111/proof.md), §§1, 3 and 5.
