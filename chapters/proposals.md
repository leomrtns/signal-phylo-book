# Proposing and accepting tree rearrangements

In a search for the highest likelihood we can try two nearest-neighbour interchanges (NNIs) and choose the better tree. What would happen if we used that same rule to sample from a posterior distribution? We would need to know how often the rule selects each tree, including how it could select the tree we have just left.

## A uniform prior and an asymmetric topology proposal

In Metropolis–Hastings, the target weight $\pi(T)$ can include both likelihood and prior [@hastings1970]. The transition proposal $q(T'\mid T)$ describes how the implementation chooses a candidate. For a proposed transition from $T$ to $T'$, accept with probability
$$
\alpha(T,T')=\min\!\left\{1,\frac{\pi(T')q(T\mid T')}{\pi(T)q(T'\mid T)}\right\}.
$$
A uniform topology prior makes the prior ratio one. It does not determine the proposal probabilities. For an unrooted binary tree with $n$ tips, choosing uniformly one of $n-3$ internal edges and then one of two alternative pairings is symmetric. Every NNI neighbour has probability $1/[2(n-3)]$ in both directions.

Consider a different procedure used by Curupixá’s topology proposal API. Draw one eligible cut edge, then an edge separated from it by just one intervening edge. Detach the side of the cut away from the target and reattach it on that target. For a broader subtree prune and regraft move the target can be any edge with no common endpoint with the cut. The reference tip, called `anchor` in the API, is just the leaf from which edges are numbered. Use the same one for the reverse proposal.

Take the seven-tip unrooted tree `(a,(b,c),(d,(e,(f,g))));`. Label the four groups meeting around the central edge as follows.

```text
        Original AB | CD                    Proposed AC | BD

  A=(b,c)       C=(e,(f,g))          A=(b,c)          B=a
         \     /                            \        /
          o---o                              o------o
         /     \                            /        \
      B=a       D=d             C=(e,(f,g))          D=d
```

There are seven terminal and four internal edges. All eleven can be chosen first. To count targets for a cut, inspect the adjacent edges at both ends. Every adjacent edge leading to an internal vertex supplies two further edges and therefore two targets. An adjacent edge ending at a leaf supplies none. Starting with A, the edges towards `b`, `c` and `a` all end at tips. Only the central edge contributes targets, C and D. After the exchange, C is adjacent to A and leads to an internal node, making two additional targets.

| First cut | Target giving the proposed tree | Total options before | Target restoring the original tree | Total options after |
| --- | --- | ---: | --- | ---: |
| A | C | 2 | B | 4 |
| B | D | 4 | A | 2 |
| C | A | 4 | D | 6 |
| D | B | 4 | C | 2 |

The four rows yield the same change of labelled topology. Adding mutually exclusive routes gives
$$
q(T'\mid T)=\frac1{11}\left(\frac12+\frac14+\frac14+\frac14\right)=\frac5{44},
\qquad
q(T\mid T')=\frac1{11}\left(\frac14+\frac12+\frac16+\frac12\right)=\frac{17}{132}.
$$
The reverse-to-forward ratio is $17/15$. There is another correct acceptance rule when the specific route $r$ is retained together with its unique inverse $r'$. Let $p_T(r)$ be its chance of selection. Accept with $\min(1,\pi(T')p_{T'}(r')/[\pi(T)p_T(r)])$. Multiplying by $\pi(T)p_T(r)$ gives the minimum of the two directional weights. That same minimum appears on reversing the route. Summing over inverse pairs therefore gives detailed balance. For the first row the route probabilities are $1/22$ and $1/44$, giving proposal ratio $1/2$. At equal target weights the accepted probability via this route is $1/44$ in both directions. This is the convention of `crpx_tree_proposal_random`. Applying an additional $17/15$ factor would count the asymmetry twice.

Curupixá’s topology-only proposals require absence of all stored lengths, including a stored zero or stem length. When lengths are parameters, specify how to transfer, propose or integrate them. For a reversible transformation of continuous parameters and auxiliary variables, the acceptance ratio includes the relevant proposal densities and the absolute Jacobian determinant [@green1995]. A topology-only copy can be used when lengths are genuinely outside the state.

## Reversible edits and a trial likelihood

A proposal has three kinds of state. The tree has connectivity, labels and lengths. A likelihood calculation has directional partials and numeric scaling factors. A sampler has a current target value, random stream and the probabilities of its proposed changes. An undo record for the tree can restore the first without restoring the others.

In Curupixá, open an exclusive edit with rollback enabled on one tree. The first modification of a node records its original fields. One `crpx_tree_edit` can accept or undo several changes together. A `crpx_likelihood_session` manages the accepted calculation and one pending trial separately. Use its edit-aware operations when one decision should commit or roll back both. A partial conditional on a subtree remains reusable as long as all information below that subtree and the relevant model remain unchanged. A length update affects the factor on that edge and its propagation towards the root. An interchange can change several paths. Directional caches need invalidation on the appropriate side of each change.

One edit has a single starting point. There is no copy of an active edit or stack of intermediate savepoints. For multiple candidates one can retain independent trees and worker-owned likelihood state, or replay recorded moves from the accepted state. Replay is cheaper in storage and requires enough information to reproduce every candidate and its reverse probability. In multiple-try Metropolis the choice of candidates, weights, reference set for the reverse move and acceptance formula must be designed together [@liu2000]. Retaining the intermediate trial with highest likelihood defines an optimisation heuristic. It does not sample the target in general.
