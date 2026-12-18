+++ 
draft = true
date = 2026-12-17T15:02:34-05:00
title = "Generative Tensor Network"
description = "Generative Modeling with Matrix Product States"
slug = ""
authors = []
tags = ['Quantum', 'ML', 'Tensor Networks']
categories = []
externalLink = ""
series = []
+++

In the fall 2026 semester I took a class on tensor networks.
This post summarizes my final project, which was replicating results from a paper titled "Unsupervised Generative Modeling with Matrix Product States", and assumes some knowledge of tensor networks (and algorithms such as DMRG), and generative modeling.

# Background

As a very quick overview, generative modeling differs from other types of machine learning in that it learns the probability distribution of the data rather than learning to classify or make predictions from data.

Tensor networks may help with addressing some challenges of generative modeling.
Notably, they can efficiently represent a high-dimensional joint probability distribution, are more interpretable, and can provide direct sampling methods.
Algorithms developed specifically for tensor networks can also very efficiently perform computations in high-dimensional spaces.

So, why can you even consider a tensor network a probability distribution?
We will answer that question by working with a matrix product state (MPS).
First, consider the Born rule:
$$
\mathbb{P}(\boldsymbol{\nu}) = \frac{|\psi(\boldsymbol{\nu})|^2}{Z}
$$

where:
- $ Z = \sum_{\boldsymbol{\nu}\in\mathcal{V}} |\psi(\boldsymbol{\nu})|^2$ is the normalization factor
- The data are bitstrings $\boldsymbol{\nu} = (\nu_1, \nu_2, \dots, \nu_N)$, where each bit is $\nu_i \in \\{0,1\\}$, and the set of all possible bitstrings is $\mathcal{V} = \\{0,1\\}^{N}$
    - Our training dataset $\mathcal{T}$ is a subset of $\mathcal{V}$, and contains $|\mathcal{T}|$ observations.
- $\psi$ is an MPS with $N$ sites, each with physical dimension 2.
    - If more resolution than provided by bits is desired, then the dimension of the open legs can be increased. Bits are just the simplest possible case and that's why they're considered here.

So - the MPS is the probability distribution function, and the bitstrings are the input to the function.
To evaluate the function, the bitstring is one-hot encoded and contracted into the open legs of the MPS. (In essence, this selects a specific slice of the bulk tensor at each site.)
Doing so gives you $\psi(\boldsymbol{\nu})$, which is a scalar probability amplitude.
After all probability amplitudes have been calcualted, we square the magnitude and normalize to obtain the probability associated with each bitstring.
The normalization factor $Z$ can be obtained by contracting the MPS with its conjugate, without enumerating all $2^N$ bitstrings.

# Training Algorithm

## Loss Function

We can start understanding the training algorithm by considering the loss function.
The goal is to fit the MPS to the empirical (ie, observed) distribution of the dataset.
We do this via maximum likelihood estimation (MLE), which means we want to minimize the negative log-likelihood (NLL), which is: $ \mathcal{L} = -\frac{1}{|\mathcal{T}|} \sum_{\boldsymbol{\nu}\in\mathcal{T}} \ln \mathbb{P}(\boldsymbol{\nu})$.
Substituting the Born rule, we get:
$$
\mathcal{L} = \ln Z - \frac{1}{|\mathcal{T}|}
\sum_{\boldsymbol{\nu}\in\mathcal{T}} \ln |\psi(\boldsymbol{\nu})|^2
$$

The original paper describes the algorithm as "DMRG-like", in that two sites are updated at once.
For that, we will orthogonalize the MPS at site $k$, so that site $k$ is the orthogonality center.
The active sites are then $k$ and $k+1$. Optimizing two sites at once allows for growth of the bond dimension, so the expressivity/complexity of the PDF being learned can change dynamically throughout the training process.

So, if the MPS is $\psi = A^{(1)}A^{(2)}\dots A^{(N)}$, then the active sites are merged into a rank 4 tensor $A^{(k,k+1)}$.
This merged bulk tensor is updated, then split back into the two sites.
<!-- Optional: insert eqn_b1.png (two-site tensor diagram from the paper). -->

The gradient of the loss function with respect to the two-site tensor (assuming real-valued MPS tensors) is:

$$
\frac{\partial\mathcal{L}}{\partial A^{(k,k+1)}} = \frac{Z'}{Z} - \frac{2}{|\mathcal{T}|}
\sum_{\boldsymbol{\nu}\in\mathcal{T}}
\frac{\psi'(\boldsymbol{\nu})}{\psi(\boldsymbol{\nu})}
$$

where the prime denotes $(\cdot)' = \frac{\partial (\cdot)}{\partial A^{(k,k+1)}}$.

As we can see, there are two contributions to the gradient: the norm term and the data term.

### Data Contribution

To compute the data term
$
\frac{2}{|\mathcal{T}|}
\sum_{\boldsymbol{\nu}\in\mathcal{T}}
\frac{\psi'(\boldsymbol{\nu})}{\psi(\boldsymbol{\nu})}
$,
we need to compute
$
\psi'(\boldsymbol{\nu})
= \frac{\partial \psi(\boldsymbol{\nu})}{\partial A^{(k,k+1)}}
$.
The derivative of a MPS is relatively simple to compute - we just "pop" off the sites with which we want the derivative with respect to.
This graphic from the original paper shows what that looks like.
<!-- Optional: insert eqn_b3.png (data contribution diagram from the paper). -->
![](eqn_b3.png)

From here, we one-hot encode each data bitstring and contract them into the physical legs.


### Norm Contribution

The norm contribution $\frac{Z'}{Z}$ is present since the MPS is not normalized during training.
Since $Z = \sum_{\boldsymbol{\nu}\in\mathcal{V}} |\psi(\boldsymbol{\nu})|^2$, we have to apply the chain rule as follows:

$$
Z' = 
\frac{\partial Z}{\partial A^{(k,k+1)}} =
\sum_{\boldsymbol{\nu}\in\mathcal{V}}
\frac{\partial Z}{\partial \psi(\boldsymbol{\nu})}
\frac{\partial \psi(\boldsymbol{\nu})}{\partial A^{(k,k+1)}}
$$

Since $\frac{\partial Z}{\partial \psi(\boldsymbol{\nu})} = 2\psi(\boldsymbol{\nu})$, we obtain $Z' = 2\sum_{\boldsymbol{\nu}\in\mathcal{V}}\psi(\boldsymbol{\nu})\psi'(\boldsymbol{\nu})$.
Graphicaly, this is just contracting the MPS with another copy of itself that has the active sites removed.
This graphic from the original paper shows what that looks like.
<!-- Optional: insert eqn_b4.png (norm contribution diagram from the paper). -->
![](eqn_b4.png)

## Algorithm Summary

- Initialize a random MPS and orthogonalize it at site $k=1$.
- Sweep forward over active pairs $(k,k+1)$ for $k=1,\ldots,N-1$:
    1. Merge the active sites.
    2. Compute the norm contribution $Z'/Z$.
    3. Accumulate the data contribution across the training set $\frac{2}{|\mathcal{T}|}
                                                                \sum_{\boldsymbol{\nu}\in\mathcal{T}}
                                                                \frac{\psi'(\boldsymbol{\nu})}{\psi(\boldsymbol{\nu})}
                                                                $.
    4. Compute the full gradient of the NLL $\frac{\partial\mathcal{L}}{\partial A^{(k,k+1)}}$.
    5. Perform a gradient descent step $A^{(k,k+1)} \gets A^{(k,k+1)} - \eta\frac{\partial\mathcal{L}}{\partial A^{(k,k+1)}}$.
    6. Split the updated tensor using SVD $A^{(k,k+1)} = U S V^\dagger$. (Truncation/cutoff is applied a this step.)
    7. Move the orthogonality center to the right, so that $A^{(k)} \gets U$ and $A^{(k+1)} \gets S V^\dagger$.
- Reverse the sweep direction and repeat, moving the orthogonality center to the left, so that $A^{(k)} \gets U S$ and $A^{(k+1)} \gets V^\dagger$.
- Repeat forward and reverse sweeps until convergence.

Some other notes:
- SVD truncation controls the bond dimension using a maximum bond dimension and a cutoff.
- Other optimizers could be used in place of gradient descent.
    - Potential usefulness of momentum / adaptive optimizers (e.g. Adam) as gradients become small.
    - Open question: how best to carry optimizer state between active pairs as bond dimensions change?

## Direct Sampling

- An advantage of the MPS representation: explicit conditional distributions permit direct, site-by-site sampling.
- One option: normalize the MPS and use the built-in ITensor sampling routine (requires the appropriate canonical form).
- Alternative: sample the MPS without globally normalizing it first, starting at site $N$ with the orthogonality center placed there.
    - The probabilities are normalized locally at each site.

At site $N$:

$$
P_N(0) =
\frac{\|A^{(N)}\delta_{\nu_N=0}\|^2}
{\|A^{(N)}\delta_{\nu_N=0}\|^2 + \|A^{(N)}\delta_{\nu_N=1}\|^2}
$$

$$
P_N(1) =
\frac{\|A^{(N)}\delta_{\nu_N=1}\|^2}
{\|A^{(N)}\delta_{\nu_N=0}\|^2 + \|A^{(N)}\delta_{\nu_N=1}\|^2}
$$

- $P_N(0) + P_N(1) = 1$.
- Draw the bit $x_N$ according to its probability: `rand() < p0 ? 0 : 1`.
- Retain the slice of the tensor corresponding to the observed bit:

$$
r = A^{(N)}\delta_{\nu_N=x_N}
$$

- At site $N-1$, account for the bit realized at site $N$.

In general, for $k=N-1,\ldots,1$:

$$
q_k(b) = \|A^{(k)}\delta_{\nu_k=b}\,r\|^2,
\qquad b\in\{0,1\}
$$

$$
P_k(b\mid x_{k+1},\ldots,x_N)
= \frac{q_k(b)}{q_k(0)+q_k(1)}
$$

- Sample $x_k$ from the conditional distribution.
- Update the retained vector:

$$
r \gets A^{(k)}\delta_{\nu_k=x_k}\,r
$$

- Continue until all sites have been sampled.
- Previously realized bits select the tensor slices that contribute to the conditional distribution at the current site.
- No need for rejection sampling or explicit construction of the joint distribution.
- Sampling cost scales linearly with the number of sites for fixed bond and physical dimensions.



# Results

### Uniform Bars & Stripes

#### Dataset

- Synthetic dataset of $n\times m$ binary black and white images.
    - Bars: any subset of the $n$ rows is black.
    - Stripes: any subset of the $m$ columns is black.
    - All-black and all-white images belong to both categories.
- Number of unique images (including the all-black and all-white images):

$$
|\mathcal{T}| = 2^n + 2^m - 2
$$

- For the $4\times4$ dataset:
    - 30 unique images, all equally probable.
    - Flatten each image into a 16-element vector.
    - Model using an MPS with 16 sites.
    - Minimum achievable training NLL:

$$
\mathcal{L}_\mathrm{min} = \ln(30) \approx 3.401197
$$

#### Training and Sampling

- Goal: MPS memorizes all 30 data points with equal probabilities and assigns zero probability to invalid images.
- Discrete KL divergence to evaluate how well the sampled distribution matches the uniform target:

$$
D_{\mathrm{KL}}(P\|Q) = \sum_x P(x)\ln\left(\frac{P(x)}{Q(x)}\right)
$$

$$
P(\boldsymbol{\nu}_j) = \frac{n_j}{N_s},
\qquad Q(\boldsymbol{\nu}_j) = \frac{1}{30}
$$

- $n_j$: number of observations of valid image $j$; $N_s$: total number of sampled images.
- Since no invalid images were sampled in this run, the empirical distribution is entirely supported on the 30 valid images.
- KL divergence is zero when the distributions are identical.

Training hyperparameters:

- 100 sweeps.
- Learning rate $\eta=0.025$.
- Maximum bond dimension $\chi_\mathrm{max}=16$.
- SVD cutoff $10^{-10}$.

- Final NLL: $3.4012$, in agreement with the original paper.

![](DEMO_RESULTS/bars_stripes_loss.png)

- Samples drawn from the trained MPS:

![](DEMO_RESULTS/bars_stripes_samples_4x4.png)

- Observed $D_{\mathrm{KL}}=0.0004$ over 50,000 samples.
- No invalid samples drawn.
- Histogram of samples, with a unique ID assigned to each image.

![](DEMO_RESULTS/histogram_sample.png)

#### Bond Dimension and Expressive Capability

- Visualize the learned bond dimensions by reshaping the sites back into the original image dimensions.
    - Sites color coded by bond dimension to their right.
    - Connections between sites labeled with bond dimension; illustrate flattening order.
    - Last site padded with zero for visualization ($N-1$ bonds for $N$ sites).

![](DEMO_RESULTS/bond_dimensions.png)

- Vary maximum bond dimension:

$$
\chi_\mathrm{max}\in\{16,14,12,10,8,6,4\}
$$

- Keep other hyperparameters fixed.
- Compare final NLL, KL divergence, and sampling validity as bond dimension varies.

![](DEMO_RESULTS/error_wrt_chi.png)

- Hyperparameters in the original paper not fully specified.
    - Chosen to reproduce the reported Bars & Stripes results.
    - Different hyperparameters can produce substantially larger bond dimensions.
- Training, sampling and bond-dimension trends suggest that the replicated algorithm behaves as expected.



#### Bond Dimensions and Sampling

- Plot the bond dimensions obtained from `linkdims`, with the last element padded by zero.
- Bond dimension grows toward the center of the MPS, reaching the cap of 800.
- Greater capacity to represent correlations across the central bipartitions.

![](mnist_bond_dimensions.png)

- Samples from the MPS after training:

![](mnist_samples_3x3.png)

- Some recognizable digit-like features, but not yet accurately generating digits.
- Training incomplete due to computational cost.
- Observation from Bars & Stripes experiments: small improvements in NLL near convergence can still noticeably improve sample quality.

## Summary

- Successfully replicated:
    - DMRG-like algorithm for optimizing an MPS according to negative log-likelihood.
    - Preliminary multithreaded implementation and environment caching.
    - Results on the uniform Bars & Stripes dataset.
    - Effect of bond dimension on expressive capability.
    - Preliminary results on downsampled MNIST.
- Incomplete / future work:
    - Experiments with random patterns (large number of experiments required).
    - Further MNIST training for accurate generation of handwritten digits.
    - GPU implementation (suggested by the original paper; not tested here).

## References

- Han et al., *Unsupervised Generative Modeling Using Matrix Product States*, Physical Review X (2018).

### Implementation and Multithreading

- Implemented in Julia using ITensor / ITensorMPS.
- Computation of each data point's contribution to the gradient is independent of all other data points (embarrassingly parallel).
- Naive implementation: repeatedly contract left and right environments for each data point at each active pair.
    - Poor scaling as both the number of MPS sites and dataset size increase.
- Precompute right environments for the forward sweep and left environments for the reverse sweep.
    - Update the environment behind the active sites as the sweep proceeds.
    - Avoid repeating the same contractions.

Naive implementation:

```text
Sweep complete, loss is: 216.83022238231501
1043.482054 seconds
(19.54 G allocations: 2.026 TiB ...)
```

Caching environments:

```text
Sweep complete, loss is: 216.83022238231501
39.881516 seconds
(167.10 M allocations: 21.077 GiB ...)
```

- Same loss, significantly reduced computation and allocations.


### MNIST

#### Dataset

- Standard benchmark dataset for computer vision.
- Subset of 1,000 images.
- Original image dimensions: $28\times28$ (784 pixels).
- Downsampled to $14\times14$ (196 pixels) for computational cost reasons.
- Binarized and flattened into 196-element vectors.
- MPS contains 196 sites.

<!-- Verify the paths to MNIST assets when transferring to the Hugo post. -->

![](mnist_data_3x3.png)

#### Training

- Original paper unclear on training specifics apart from maximum bond dimension (runtime, hardware, sweeps, truncation cutoff, etc.).
- Hyperparameters:
    - Maximum bond dimension $\chi_\mathrm{max}=800$.
    - Random initial MPS: `random_mps(sites; linkdims=6)`.
    - 20 sweeps with cutoff $10^{-9}$.
    - Remaining 105 sweeps with cutoff $10^{-13}$ after observing a plateau.
- Parallelized the data contribution across 32 CPU cores.
- Approximately 30 hours of wall time on the Pitt CRC cluster.
- Training stopped early due to CPU time and allocation limits.
- NLL continues to decrease, but more slowly than for Bars & Stripes.

![](results_mnist_OJNzzz/loss_history.png)