+++ 
draft = false
type = "post"
showTableOfContents = true
date = 2026-12-17T15:02:34-05:00
title = "Generative Modeling with Matrix Product States"
description = "Tensor network methods for learning high-dimensional joint probability distributions."
slug = "generative-mps"
authors = []
tags = ['ML', 'Tensor Networks']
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

# Direct Sampling
An advantage of the MPS representation is that it is relatively simple to compute explicit conditional distributions at each site.
This permits direct, site-by-site sampling.
We start at site $N$ with the orthogonality center placed there.
Then, the probability of that site returning a $0$ or $1$ when sampled is calculated as follows, where $P_N(0) + P_N(1) = 1$.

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

Once the probability is calculated, we can sample bit $\nu_N$ using this ternary psuedo-code thing: `rand() < p0 ? 0 : 1`.

When sampling site $N-1$, the observation at site $N$ alters the conditional distribution at $N-1$.
So, we must tetain the slice of the tensor corresponding to the observed bit, using $r = A^{(N)}\delta_{\nu_N=x_N}$.
In general, for $k=N-1,\ldots,1$:
- Calculate $q_k(b) = \|A^{(k)}\delta_{\nu_k=b}\,r\|^2$ where $b\in\{0,1\}$
- Calculate the probabilities as $P_k(b\mid x_{k+1},\ldots,x_N) = \frac{q_k(b)}{q_k(0)+q_k(1)}$
- Sample $x_k$ from the conditional distribution.
- Update the retained vector: $r \gets A^{(k)}\delta_{\nu_k=x_k}r$

The above process is repeated until all sites have been sampled. The sampling cost scales linearly with the number of sites for fixed bond and physical dimensions.

# Results

For a demonstration we will train the MPS on the "Uniform Bars & Stripes" dataset, which is a synthetic dataset of $n\times m$ binary black and white images.
As the name suggests, an image can contain either bars or stripes but not both.
- Bars: any subset of the $n$ rows is black.
- Stripes: any subset of the $m$ columns is black.
- All-black and all-white images belong to both categories.
- Number of unique images (including the all-black and all-white images): $|\mathcal{T}| = 2^n + 2^m - 2$

For a $4\times4$ dataset, there are 30 unique images.
The 16 pixel image is flattened into a 16-element vector, and a MPS with 16 sites is trained.
The minimum achievable training NLL is $\mathcal{L}_\mathrm{min} = \ln(30) \approx 3.401197$, which is one of the ways we can check for success.

## Training

We expect to see that the MPS memorizes all 30 data points with equal probabilities and assigns zero probability to invalid images.
The discrete KL divergence will be to evaluate how well the sampled distribution matches the target distribution (which is simply a uniform distribution).

The following hyperparameters are used:
- 100 sweeps
- Learning rate $\eta=0.025$
- Maximum bond dimension $\chi_\mathrm{max}=16$
- SVD cutoff $10^{-10}$

And, the discrete KL divergence is:
$$
D_{\mathrm{KL}}(P\|Q) = \sum_x P(x)\ln\left(\frac{P(x)}{Q(x)}\right)
$$
where:
- $P(\boldsymbol{\nu}_j) = \frac{n_j}{N_s}$
- $Q(\boldsymbol{\nu}_j) = \frac{1}{30}$
- $n_j$: number of observations of valid image $j$; $N_s$: total number of sampled images.

The training loss (shown below) converges to a NLL of $3.4012$, which is in agreement with the original paper.
![](DEMO_RESULTS/bars_stripes_loss.png)

We also draw samples from the trained MPS:
![](DEMO_RESULTS/bars_stripes_samples_4x4.png)

Over 50,000 samples, the KL divergence was observed to be $D_{\mathrm{KL}}=0.0004$.
Importantly, no invalid samples drawn.
A histogram of samples is shown below, with a unique ID assigned to each image.
![](DEMO_RESULTS/histogram_sample.png)

## Bond Dimension and Expressive Capability

The original paper also included some experiments where the bond dimension was varied, so we will replicate that here.
We can visualize the learned bond dimensions by reshaping the sites back into the original image dimensions.
The sites are color coded by bond dimension to their right, and connections between sites are labeled with bond dimension. They also illustrate the flattening order.
(The last site is padded with zero for visualization ($N-1$ bonds for $N$ sites).)
![](DEMO_RESULTS/bond_dimensions.png)

We can also vary the maximum bond dimension as $\chi_\mathrm{max}\in\{16,14,12,10,8,6,4\}$, while keeping other hyperparameters fixed.
Then, we can compare the final NLL and KL divergence as bond dimension varies.
Somewhat unsurprisingly, if we know a maximum bond dimension of 16 is required to fully learn the data, restricting the max bond dimension produces worse results.

![](DEMO_RESULTS/error_wrt_chi.png)

A final note: hyperparameters in the original paper not fully specified.
Values here were chosen to reproduce the reported Bars & Stripes results.
Different hyperparameters can produce substantially larger bond dimensions.
Regardless, the training, sampling and bond-dimension trends suggest that the replicated algorithm behaves as expected.

# Summary

This project involved replicating an DMRG-like algorithm for optimizing and using an MPS for generative modeling.
The DMRG-like algorithm was implemented in Julia using the ITensor ecosystem, and results have been obtained on the uniform Bars & Stripes dataset that match the original paper.

I also made a multithreaded implementation of the algorithm, which parallelizes over the computation of the data term in the loss function gradient.
This was done since I tried to get good results on a downsampled version of the MNIST handwritten digit dataset, which was very computationally intensive.
Those results aren't shown here since this post is already way too long, and since they're not very good.
(I've also not tried moving this to a GPU yet.)

# References

- Han et al., *Unsupervised Generative Modeling Using Matrix Product States*, Physical Review X (2018).