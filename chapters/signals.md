# What is the signal in a tree?

Consider four measurements, $2,4,8,10$, one for each of the species A, B, C and D. A and B are sisters, as are C and D. Most of the variation seems to be between the two pairs. How much is most? And if we make the measurements more precise, which part of the variation do we expect to disappear?

The first question can be answered with the four numbers and the grouping. For the second we need to know something about how the numbers were obtained.

## Variation at two scales

The mean is 6. Subtract it and we have $(-4,-2,2,4)$. The sum of squared deviations is 40. The means within the two pairs are 3 and 9. Replacing each observation by its pair mean gives $(3,3,9,9)$ and leaves residuals $(-1,1,-1,1)$. The residual sum of squares is 4. The remaining 36 units, or 90% of the total, correspond to the difference between the pairs.

We have just carried out a one-way analysis of variance. It is also useful to write it as a change of basis. In the order A, B, C, D, consider the four vectors
$$
\begin{aligned}
u_0&=(1,1,1,1)/2,\\
u_1&=(-1,-1,1,1)/2,\\
u_2&=(-1,1,0,0)/\sqrt2,\\
u_3&=(0,0,-1,1)/\sqrt2.
\end{aligned}
$$
They are mutually orthogonal and have unit length. Taking scalar products with the observation vector $x$ gives $12,6,\sqrt2,\sqrt2$. We can reconstruct each measurement by multiplying each vector by its coefficient and adding the four results. The first coefficient is twice the mean, a consequence of using a unit vector. The square of the second coefficient gives the 36 units between pairs. The last two contribute two units each.

Now exchange B and C on the tree, keeping the measurements with their species. The two means become 5 and 7. The difference between the pairs now accounts for $4/40=10\%$ of the variation. Sorting the observations before assigning them to tips would have given us the first answer whatever the true history. For this reason the origin of a tree matters if we want to use it to interpret a trait.

## Which frequencies?

A signal measured at regular intervals has a natural ordering. The left-to-right order in which we happen to draw the tips of a tree is arbitrary. Rotating a cherry exchanges adjacent observations and can change an ordinary Fourier transform of that list. We can instead specify which pairs of observations should have similar values and by how much [@shuman2013].

Let $W$ be a symmetric matrix of non-negative weights with zero diagonal, $D_{ii}=\sum_j W_{ij}$ and $L=D-W$. This last matrix is the graph Laplacian. For any real vector $x$,
$$
x^\mathsf{T}Lx=\sum_{i<j}W_{ij}(x_i-x_j)^2.
$$
We obtain this expression by expanding the squares. Each $x_i^2$ occurs with total weight $D_{ii}$, and the cross-products give $-x^\mathsf{T}Wx$. A signal that differs little between strongly connected observations has a low value of this quadratic form.

For our example put weight $a$ between sisters and $b$ between every other pair, with $a>b>0$. This is a graph on the tips. The internal vertices of the phylogeny have been omitted. Direct multiplication gives the eigenvalues of $L$ for the four vectors above,
$$
\lambda_0=0,\qquad \lambda_1=4b,\qquad \lambda_2=\lambda_3=2(a+b).
$$
The difference between the two pairs has a lower graph frequency than the differences within either pair. The last two eigenvalues coincide. Any orthogonal rotation of those two contrasts gives equally good eigenvectors. Their combined squared coefficient is unchanged. When two numerical implementations give different vectors in this subspace, we can still compare the amount of variation assigned to it.

At $a=b$ we lose the distinction between the three non-constant directions. At $b=0$ the two pairs become disconnected, so even a large difference between the pair means costs nothing. Which relationships we encode in $W$ has a considerable effect on what we subsequently call a smooth signal.

## How much smoothing?

Suppose we want fitted values $z$ close to the observations, with a penalty for differences between neighbours. Minimise
$$
\|x-z\|^2+\tau z^\mathsf{T}Lz,\qquad \tau\ge0.
$$
Setting the derivative to zero gives $(I+\tau L)z=x$. In the basis of eigenvectors we simply multiply coefficient $j$ by $1/(1+\tau\lambda_j)$. The overall mean is unchanged. With $a=3$, $b=1/2$ and $\tau=1/2$, the difference between pairs is halved and the differences within pairs are multiplied by $2/9$.

If the difference between A and B arose from a recent adaptation, smoothing has just removed much of the signal of interest. Replicate measurements of A and B would help us quantify the measurement error. The frequency of a contrast alone tells us little about its origin.

## The same contrasts under an evolutionary model

Now give each terminal edge length $t$ and each edge from the root to a pair length $s$. Assume a fixed root value and independent Brownian increments with variance $\sigma^2$ per unit length. The covariance matrix for one pair, apart from the factor $\sigma^2$, is
$$
\begin{pmatrix}s+t&s\\s&s+t\end{pmatrix}.
$$
The two pairs have zero covariance conditional on the root. The variance of the coefficient along $u_1$ is $\sigma^2(2s+t)$, whereas the two contrasts within pairs each have variance $\sigma^2t$. A large difference between pairs may be quite ordinary if $s$ is large. For $s=4$ and $t=1$, the three squared contrasts divided by their respective variance factors are $36/9,2/1,2/1$. The first contrast now accounts for half the total of these standardised squares.

Here the symmetry of the tree gives us the same basis for two different calculations. An arbitrary tree, heterogeneous variances or a different choice of graph need not give that coincidence. In comparative analysis we often want to divide out the covariance expected from shared ancestry [@felsenstein1985]. In smoothing we deliberately reduce some contrasts more than others. The distinction becomes important when we use the transformed observations in a regression.

If the four numbers were averages of duplicate measurements, the differences within species would give us another set of contrasts. We use both sets to [estimate the variance components](mixed-models.md#fitting-the-eight-measurements-by-contrasts) and calculate how much to shrink each difference.

## From four species to many

For unequal group sizes $m,n$, a unit contrast constant within each daughter group has entries $-\sqrt{n/[m(m+n)]}$ and $\sqrt{m/[n(m+n)]}$ respectively. The coefficient is $\sqrt{mn/(m+n)}$ times the difference of the two means. Its entries sum to zero, so it is orthogonal to any contrast constant over the combined group. On a rooted binary tree, one such contrast per internal node and a constant vector give a full orthonormal basis. Subtree sizes and sums suffice to compute the coefficients in one postorder traversal, without storing a dense matrix.

This decomposition describes variation in the observed values. To account for unequal branch lengths, the [calculation of independent contrasts](traits.md) uses the variances inherited from the two subtrees. If we only have pairwise similarities, we can construct a [neighbour graph](neighbours.md) and examine how the result changes with the neighbourhood size. These are different ways of specifying which observations we expect to resemble one another.
