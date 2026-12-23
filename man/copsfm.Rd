\name{copsfm}
\alias{copsfm}
\title{Stochastic Frontier with Dependent, and Optionally Skewed, Error Components}
\description{
Fits a cross-sectional stochastic frontier in which the noise \eqn{v} and the
inefficiency \eqn{u} may be \emph{dependent}, with the dependence carried by a
copula, and in which the \emph{noise itself may be skewed}. Every other model
in the package assumes independence and a symmetric \eqn{v}.
}
\usage{
copsfm(formula, data,
       copula = c("gaussian", "fgm", "frank",
                  "clayton", "clayton90", "clayton180", "clayton270",
                  "gumbel", "gumbel90", "gumbel180", "gumbel270",
                  "joe", "joe90", "joe180", "joe270", "independent"),
       inefdec = TRUE,
       udist = c("hnormal", "exponential", "tnormal", "gamma"),
       vdist = c("normal", "logistic", "glogistic", "laplace"),
       n_nodes = 128, maxit.bobyqa = 10000, maxit.psoptim = 1000,
       maxit.optim = 1000, start_val = FALSE, PSopt = FALSE,
       optHessian = TRUE, Method = "L-BFGS-B", verbose = FALSE,
       keep_objective = FALSE, rand.psoptim = NULL)
}
\arguments{
\item{formula}{Two-sided formula for the frontier, \code{y ~ x1 + x2}. A
  \code{|} segment is an error: variance determinants are not yet supported
  alongside a copula.}
\item{data}{A \code{data.frame}.}
\item{copula}{The dependence family. See \sQuote{Choosing a family} below.

  \tabular{llll}{
   \bold{family} \tab \bold{parameter} \tab \bold{independence at} \tab \bold{dependence it can express} \cr
   \code{"gaussian"} \tab \eqn{\rho \in (-1,1)} \tab 0 \tab both signs, no tail dependence \cr
   \code{"fgm"} \tab \eqn{\theta \in [-1,1]} \tab 0 \tab both signs but \bold{weak}: Spearman \eqn{\rho = \theta/3} \cr
   \code{"frank"} \tab \eqn{\theta \in \mathbb{R}} \tab 0 \tab both signs, full range, no tail dependence \cr
   \code{"clayton"} \tab \eqn{\theta > 0} \tab \eqn{\theta \to 0} \tab positive, \bold{lower}-tail dependence \cr
   \code{"gumbel"} \tab \eqn{\theta \ge 1} \tab 1 \tab positive, \bold{upper}-tail dependence \cr
   \code{"joe"} \tab \eqn{\theta \ge 1} \tab 1 \tab positive, heavier upper tail than Gumbel
  }

  Clayton, Gumbel and Joe carry \emph{only positive} dependence, which is a
  real restriction: nothing rules out a negative association between noise and
  inefficiency, and against negatively dependent data those families can only
  report the independence boundary. The \code{90} and \code{270} suffixes are
  the rotations that reverse the sign, and \code{180} is the survival copula,
  which preserves it. So \code{"clayton270"} gives lower-tail dependence with a
  negative association.

  \code{"independent"} sets \eqn{c \equiv 1} and estimates no dependence
  parameter. It is not a null option: combined with \code{vdist} it fits the
  skewed-noise frontier on its own, which is a different model from anything
  \code{\link{sfm}} offers.}
\item{inefdec}{\code{TRUE} for a production frontier, \code{FALSE} for cost.}
\item{udist}{Marginal distribution of the inefficiency \eqn{u}.
  \code{"hnormal"} is half-normal with scale \eqn{\sigma_u};
  \code{"exponential"} has mean and standard deviation \eqn{\sigma_u}.
  \code{"tnormal"} is \eqn{N(\mu, \sigma_u^2)} truncated to positive values
  and reports \code{mu}; \eqn{\mu = 0} is the half-normal. \code{"gamma"} has
  scale \eqn{\sigma_u} and reports its shape as \code{shape_u}, so its mean is
  \code{shape_u * sigma_u}; a shape of 1 is the exponential. See \sQuote{How
  well the inefficiency shape is estimated}.}
\item{vdist}{Marginal distribution of the noise \eqn{v}. \code{"normal"} is
  \eqn{N(0, \sigma_v^2)}. \code{"logistic"} and \code{"glogistic"} are the
  generalized logistic of Bonanno and Domma (2022), centred so that
  \eqn{E[v] = 0} for every parameter value:
  \deqn{G(v) = \left(1 + e^{-z}\right)^{-\alpha_v}, \qquad
        z = v/\delta_v + \psi(\alpha_v) - \psi(1).}
  \code{"logistic"} fixes \eqn{\alpha_v = 1} and \code{"glogistic"}
  estimates it, bounded to \eqn{[0.05, 20]}. \eqn{\alpha_v < 1} skews the
  noise negative and \eqn{\alpha_v > 1} positive. \bold{The reported scale is
  named \code{delta_v}, not \code{sigma_v}, because it is not the standard
  deviation}: \eqn{\mathrm{Var}(v) = \delta_v^2[\psi'(\alpha_v) + \psi'(1)]},
  so a logistic with \eqn{\delta_v = 1} has standard deviation
  \eqn{\pi/\sqrt{3} = 1.814}.

  \code{"laplace"} is the symmetric Laplace (double exponential),
  \eqn{f(v) = e^{-|v|/\delta_v} / (2\delta_v)}, with heavier tails than the
  normal. Its scale is also reported as \code{delta_v}: the standard deviation
  is \eqn{\sqrt{2}\,\delta_v}. New in 1.3.0. Do not confuse it with
  \code{sfm(model_name = "TSL")}, where the skew-Laplace is the distribution
  of the \emph{inefficiency}.}
\item{n_nodes}{Accuracy of the integral over \eqn{u}. The nodes are placed
  per observation (see Details); \code{n_nodes} sets the target error in
  \eqn{\log f}: about \eqn{10^{-10}} at the default 128, ten times looser for
  every 32 fewer and ten times tighter for every 32 more. Before 1.3.0 this was
  the size of one fixed grid.}
\item{keep_objective}{Logical. Retain the likelihood closure on the fitted object as \code{$objective}, so the score-based tools can difference it: \code{vcov(type = "bhhh")} (OPG/BHHH standard errors), \code{\link{influence_sfa}}, the \pkg{sandwich} methods, \code{\link{TIC}} and \code{vuong}. New in 1.3.0. \code{FALSE} by default, because a closure carries its enclosing environment, so a fit saved with one serializes the estimation data and the quadrature nodes alongside the results.}
\item{start_val}{\code{FALSE} (the default) to build starting values from
  the data, or a numeric vector giving them directly, in the order of the rows
  of \code{out} and on their scale: \code{sigma_u}, \code{sigma_v} (or
  \code{delta_v}) and \code{alpha_v} as positive numbers, not their logs. A
  vector of the wrong length is an error. Before 1.3.0 a numeric
  \code{start_val} was ignored.}
\item{maxit.bobyqa, maxit.psoptim, maxit.optim, PSopt, optHessian,
  Method, verbose, rand.psoptim}{As in \code{\link{sfm}}.}
}
\details{
In brief:
\itemize{
  \item The frontier slopes behave normally. The dependence parameter does
    not: it needs several thousand observations, and at \eqn{n = 2000} its
    sign can come out wrong, taking \eqn{\sigma_u} with it (0.57 against a
    truth of 1 in the design below).
  \item Below a crossover between \eqn{n = 400} and \eqn{n = 1000}, plain
    \code{\link{sfm}} estimates \eqn{\sigma_u} with a lower RMSE than the true
    copula does.
  \item Prefer \code{copula = "frank"} or \code{"clayton"}. The dependence
    parameter of the other families is weakly identified, and \code{copsfm}
    warns when you pick one.
  \item \eqn{\alpha_v} (\code{vdist = "glogistic"}) is consistent but noisy,
    and below about \eqn{n = 2000} it can return its upper bound.
  \item The integral over \eqn{u} is accurate to about \eqn{10^{-10}} per
    observation in \eqn{\log f} at the default \code{n_nodes}, in the tails
    as well as the bulk.
}
Each point is measured in the subsections below.

\subsection{The model}{
The package's taxonomy already writes the general joint density as
\deqn{f_{V,U}(v,u) = f_V(v)\,f_U(u)\,c(F_V(v), F_U(u); \rho),}
with every existing specification setting \eqn{c \equiv 1}. This function
relaxes that, \emph{and} lets the two marginals vary. Composing over
\eqn{v = \varepsilon + Su},
\deqn{f_\varepsilon(\varepsilon) = \int_0^\infty f_V(\varepsilon + Su)\,f_U(u)\,
      c\!\left(F_V(\varepsilon + Su), F_U(u)\right) du,}
a one-dimensional integral evaluated by Gauss--Legendre quadrature rather than
by simulation.
}

\subsection{Quadrature nodes}{
With a tail-dependent copula (Clayton, Gumbel, Joe, their rotations, and the
Gaussian) the integrand over \eqn{u} can be a narrow spike where \eqn{F_U(u)}
matches the noise's tail probability: at \eqn{\varepsilon = -4} with a Clayton
copula, nearly all of the mass sits near \eqn{u = 10^{-6}}. A
fixed grid misses it. Up to 1.2.0 the 128 fixed nodes on \eqn{u = t/(1-t)} were
off by more than \eqn{10^{-6}} per observation in \eqn{\log f} in 232 of 256
combinations of copula, marginals and orientation at \eqn{\varepsilon} from -6
to 4, by 0.1 already at \eqn{\varepsilon = 1} with Clayton90, and by up to 35
further out. The marginal CDFs are also computed in both tails without
cancellation, since the upper-tail families read \eqn{1 - F}.

Since 1.3.0 each observation's range of \eqn{u} is cut where the log-odds of
\eqn{F_U(u)} or of \eqn{F_V(\varepsilon + Su)} cross a fixed set of levels, and
at the kink of the Laplace density. Every piece is weighed by the integrand at
its ends; pieces with negligible mass are dropped, and the rest are cut into
enough equal sub-pieces in \eqn{\log u} that Gauss--Legendre resolves them,
using a bound on how far the log-integrand can move inside a piece. Against
\code{integrate()} on a partition fine enough to resolve every spike (two
references agreeing to \eqn{10^{-13}}), the largest error per observation in
\eqn{\log f} is \eqn{9 \times 10^{-9}} over every copula, both inefficiency
distributions, every noise distribution and both orientations at
\eqn{\varepsilon} from -6 to 4, and \eqn{10^{-7}} over 240 random parameter
draws. It costs about 190 nodes per observation where the fixed grid used 128,
and a fit takes about three times as long.
}

\subsection{Skewed noise, and what it is for}{
Bonanno and Domma (2022) argue that
the \dQuote{wrong skewness} anomaly is a specification failure rather than a
small-sample accident. The third central moment of the composed error is
\deqn{E[(\varepsilon - E\varepsilon)^3] = J\,E[(u-Eu)^3] + E[(v-Ev)^3]
      + 3\mathrm{cov}(u^2, v) + 3J\,\mathrm{cov}(u, v^2)
      - 6[E(u)+J\,E(v)]\mathrm{cov}(u,v),}
so it depends on the skew of \eqn{v} and on the dependence between \eqn{v} and
\eqn{u}, not only on the skew of \eqn{u}. In a model where \eqn{v} is symmetric
and independent of \eqn{u} the first term is the only one, and a positive
residual skew has nowhere to go but \eqn{\sigma_u = 0}. \code{vdist =
"glogistic"} gives it somewhere else to go.

Their four specifications are four \code{(copula, vdist)} pairs, all with
\code{udist = "exponential"}:

\tabular{lll}{
 \bold{their label} \tab \bold{call} \tab \cr
 (I,S) \tab \code{copula = "independent", vdist = "logistic"} \tab independence, symmetric \eqn{v} \cr
 (I,A) \tab \code{copula = "independent", vdist = "glogistic"} \tab independence, skewed \eqn{v} \cr
 (D,S) \tab \code{copula = "fgm", vdist = "logistic"} \tab dependence, symmetric \eqn{v} \cr
 (D,A) \tab \code{copula = "fgm", vdist = "glogistic"} \tab dependence, skewed \eqn{v}
}
}

\subsection{Verification against the closed form, and two corrected moment formulas}{
The paper derives the composed density in closed form for
this case, as a sum of four Gauss hypergeometric terms: Theorem 1 for a
production frontier and Theorem 2 for a cost frontier. This function computes
it by quadrature instead, and the two agree to about \eqn{10^{-14}} in
\eqn{\log f} across \eqn{\alpha_v}, \eqn{\theta} and both orientations; the
check is in \code{test-copsfm.R}. Note that the paper's summary moment formulas
are not all consistent with its own appendix: Eq. (9)'s dependence term is half
what the appendix's \eqn{\mathrm{cov}(U,V)} implies, and Eq. (10)'s leading
term is \eqn{-2\delta_u^3} where an exponential's third central moment is
\eqn{+2\delta_u^3}. Simulation follows the appendix. The density theorems (which are what is implemented here) are correct.

The same two slips appear in Eq. (10) and Eq. (11) of the earlier production
paper (Bonanno, De Giovanni and Domma 2017), and the corrected expressions have
since been derived and pinned. Writing \eqn{D = \psi(2\alpha_v) -
\psi(\alpha_v)}, the covariance is \eqn{\mathrm{cov}(u,v) = \theta
\delta_u \delta_v D / 2} (twice the published value), so for a production
frontier
\deqn{\mathrm{Var}(\epsilon) = \delta_u^2 + \delta_v^2[\psi'(\alpha_v) +
\psi'(1)] - \theta \delta_u \delta_v D}
and
\deqn{E[(\epsilon - E\epsilon)^3] = -2\delta_u^3 +
\delta_v^3[\psi''(\alpha_v) - \psi''(1)] + \tfrac{3}{2}\theta \delta_u
\delta_v \{\delta_u D + \delta_v[\psi'(\alpha_v) - \psi'(2\alpha_v) -
D^2]\}.}
The published dependence bracket carries an extra \eqn{\psi'(\alpha_v) +
\psi'(1)} on top of the factor of two. Both corrections rest on the FGM
copula's exact factorization \eqn{E[g(v)h(u)] = E[g]E[h] + \theta\,
E[g(v)(1-2G_v)]\, E[h(u)(1-2F_u)]}, whose two generalized-logistic weights are
\eqn{-\delta_v D} and \eqn{\delta_v^2[\psi'(\alpha_v) -
\psi'(2\alpha_v) - D^2]}; those are verified to \eqn{10^{-9}} in
\code{test-wrongskew-suite.R}. \code{\link{skewness_decomp}} computes the
three pieces for any fit.
}

\subsection{How well the noise shape is estimated}{
\bold{\eqn{\alpha_v} is consistent but noisy, and below about \eqn{n = 2000} it
can return its upper bound.} Measured over 12 replications at each size, data
generated at \eqn{\alpha_v = 2.5}, \eqn{\sigma_u = 0.9}, \eqn{\delta_v = 0.4}
and (for FGM) \eqn{\theta = 0.7}:

\tabular{lrrrrr}{
 \bold{copula} \tab \eqn{n} \tab \bold{median} \eqn{\hat\alpha_v} \tab \bold{IQR} \tab \bold{on the bound} \tab \bold{RMSE} \cr
 independent \tab 1000  \tab 2.54 \tab [1.49, 10.21] \tab 3/12 \tab 1.88 \cr
 independent \tab 4000  \tab 3.05 \tab [2.38, 3.31]  \tab 0/12 \tab 1.20 \cr
 independent \tab 16000 \tab 2.77 \tab [2.21, 2.90]  \tab 0/12 \tab \bold{0.48} \cr
 FGM \tab 1000  \tab 3.53 \tab [1.92, 4.61] \tab 1/12 \tab 4.27 \cr
 FGM \tab 4000  \tab 2.78 \tab [2.63, 3.90] \tab 0/12 \tab 1.25 \cr
 FGM \tab 16000 \tab 2.63 \tab [2.38, 2.95] \tab 0/12 \tab \bold{0.61}
}

\eqn{\sigma_u} and \eqn{\delta_v} are unaffected throughout: their medians
stay within 2\% of the truth at every size, as does \eqn{\hat\theta} by
\eqn{n = 16000} (0.689 against 0.7). So the cost of a poorly determined
\eqn{\alpha_v} falls on \eqn{\alpha_v} alone.

\bold{On an individual sample the profile can be monotone all the way to the
bound}, and the boundary point can genuinely attain a higher likelihood than
the truth. On one such sample at \eqn{n = 2000} the profile log-likelihood rose
from -2627.5 at \eqn{\alpha_v = 1.5} to -2622.5 at \eqn{\alpha_v = 20} (the
truth attaining -2626.3), with \eqn{\hat\theta} falling from 0.73 to 0.38 along
the way: \eqn{\alpha_v} trades off against the dependence parameter and the
intercept, not against the two scales. Read a boundary \eqn{\hat\alpha_v} as
\dQuote{the noise is skewed, direction known, magnitude not}, and compare
against \code{vdist = "logistic"} rather than reporting the number.
}

\subsection{How well the inefficiency shape is estimated}{
\code{udist = "tnormal"} and \code{"gamma"} add a shape parameter to \eqn{u}.
Beside a copula, the shape, the dependence parameter and the level of
inefficiency compete to explain the same skewness. The table gives the expected
standard error of \eqn{E[u]} as a share of \eqn{E[u]}, from the information
matrix at \eqn{n = 2000} and \eqn{\sigma_v = 0.4}, with \eqn{\sigma_u = 1} for
the half-normal and truncated normal and a gamma of variance 1.
The ranges run over \eqn{\mu} from -1 to 2.5 and over gamma shapes from 0.5
to 4:

\tabular{lrrr}{
 \bold{copula} \tab \bold{hnormal} \tab \bold{tnormal} \tab \bold{gamma} \cr
 independent \tab 0.04 \tab 0.08 to 0.18 \tab 0.07 to 0.21 \cr
 joe180 (1.8) \tab 0.04 \tab 0.09 to 0.14 \tab 0.08 to 0.17 \cr
 clayton (1) \tab 0.04 \tab 0.11 to 0.17 \tab 0.09 to 0.20 \cr
 gumbel180 (1.5) \tab 0.06 \tab 0.13 to 0.20 \tab 0.12 to 0.20 \cr
 frank (3) \tab 0.07 \tab 0.13 to 0.29 \tab 0.14 to 0.67 \cr
 clayton90 (1) \tab 0.05 \tab 0.30 to 0.41 \tab 0.18 to 0.84 \cr
 gaussian (0.5) \tab 0.21 \tab 1.91 to 7.21 \tab 1.90 to 5.32
}

So \code{copula = "gaussian"}, which is the default, is refused with these two
marginals: name another family. \code{"independent"}, \code{"clayton"},
\code{"gumbel180"} and \code{"joe180"} are accepted, and every other family
gives a warning. The shape is less precise again: for a gamma shape of 2 without
a copula its standard error is 0.22 of its value, against 0.12 for
\eqn{E[u]}. Read the inefficiency through its mean and not through \code{mu}
or the shape.
}

\subsection{Choosing a family}{
The families differ in
two things that matter: whether they admit negative dependence, and where they
concentrate it. Gaussian and Frank spread association evenly and have no tail
dependence; Clayton concentrates it in the lower tail and Gumbel and Joe in the
upper; FGM can only express weak association at all.

Against that, weigh what the next subsection establishes: the dependence
parameter is estimated very imprecisely. On a Gaussian design at
\eqn{n = 600} its sampling standard deviation is 0.385 against a truth of 0.5.
Offering fifteen families does not make that better, and it makes one thing
worse: with fifteen candidates, some family will attain the highest
likelihood on independent data by chance. On a sample generated with
\emph{independent} \eqn{v} and \eqn{u}, the fitted log-likelihoods across
families span only about 0.8, and the best of them reports \eqn{\theta = 1.83}
for Gumbel. Treat a family comparison as descriptive, not as evidence of a
dependence structure, and prefer a family chosen for a reason to one chosen by
its likelihood.
}

\subsection{How well the dependence parameter is estimated}{
\bold{The dependence parameter needs a large sample. This is the thing to know
before using it.} The frontier slopes behave normally, but \eqn{\rho} does not.
A correct density does not imply an estimable parameter. \code{"frank"} and
\code{"clayton"} recover theirs: on 25 samples per family, generated from that
family at \eqn{n = 400} and refitted with it, the mean estimates were 5.43
against 5 and 2.24 against 2, with no fit on the independence bound.
\bold{For the families below \eqn{\theta} is weakly identified, and
\code{copsfm} warns when you pick one.} Same design, truth \eqn{\theta = 2}:

\tabular{lllrr}{
 \bold{family} \tab \bold{mean / median} \tab \bold{middle 80\%} \tab \bold{on the independence bound} \tab \bold{same, one start} \cr
 \code{"clayton90"} \tab 4.27 / 2.28 \tab 1.2 to 9.9 \tab 0\% \tab 32\% \cr
 \code{"clayton180"} \tab 1.43 / 1.51 \tab 0.5 to 2.1 \tab 0\% \tab 8\% \cr
 \code{"clayton270"} \tab 3.22 / 1.86 \tab 0.3 to 5.7 \tab 8\% \tab 56\% \cr
 \code{"gumbel"} \tab 1.86 / 1.62 \tab 1.0 to 3.2 \tab 28\% \tab 48\% \cr
 \code{"gumbel90"} \tab 4.38 / 1.34 \tab 1.0 to 17.0 \tab 32\% \tab 64\% \cr
 \code{"gumbel180"} \tab 2.45 / 1.86 \tab 1.6 to 4.2 \tab 0\% \tab 0\% \cr
 \code{"gumbel270"} \tab 2.58 / 1.87 \tab 1.3 to 3.2 \tab 0\% \tab 52\% \cr
 \code{"joe"} \tab 2.49 / 2.19 \tab 1.5 to 4.2 \tab 4\% \tab 40\% \cr
 \code{"joe90"} \tab 2.15 / 1.83 \tab 1.0 to 3.5 \tab 8\% \tab 44\% \cr
 \code{"joe180"} \tab 2.04 / 2.03 \tab 1.6 to 2.6 \tab 0\% \tab 0\% \cr
 \code{"joe270"} \tab 5.94 / 2.36 \tab 1.7 to 14.4 \tab 0\% \tab 100\%
}

The likelihood of these families often has two local optima, one at
independence and one away from it. Since 1.3.0 \code{copsfm} searches from
independence, from weak and from strong dependence, and keeps the best fit; the
last column is the rate when it searches from independence only, as before. The
extra searches raised the log-likelihood in 118 of these 275 samples, by up to
6.3, and lowered it in none. They make a fit 1.5 to 4 times as long.
A numeric \code{start_val} is used as the only start.

A better fit is not always a better estimate. The RMSE of
\eqn{\hat\sigma_u} fell in six families (from 0.38 to 0.22 for
\code{"clayton270"}) but rose in three (from 0.14 to 0.27 for
\code{"joe270"}). \eqn{\hat\theta} can also run to very high values, up to
its upper limit (16\% of the \code{"gumbel90"} fits), where the likelihood
hardly changes with it. Read such an estimate as strong dependence of unknown
size.

Each density is checked against the second mixed partial of its own CDF, and
each sampler against the family's theoretical Spearman correlation, so the
imprecision is not an error in either.

\bold{Prefer \code{"frank"} or \code{"clayton"}}, and treat an estimate from any
other family as exploratory.

On a Gaussian-copula design with true \eqn{\rho = 0.6}, \eqn{\sigma_U = 1},
\eqn{\sigma_V = 0.4}:

\tabular{lrrr}{
\eqn{n} \tab \eqn{\hat\rho} \tab \eqn{\hat\sigma_U} \tab \eqn{\hat\sigma_V} \cr
2000    \tab -0.247 \tab 0.571 \tab 0.275 \cr
8000    \tab  0.528 \tab 0.921 \tab 0.379 \cr
20000   \tab  0.571 \tab 0.971 \tab 0.389
}

It is consistent (the estimates converge on the truth) but at \eqn{n = 2000}
the sign can come out wrong. The cause is joint identification rather than a
bad optimiser: with \eqn{\beta} and the scales held at their true values the
likelihood peaks exactly at \eqn{\rho = 0.6}, so \eqn{\rho} is well identified
\emph{conditionally}; it is the trade-off against \eqn{\sigma_U}, \eqn{\sigma_V}
and the intercept that defeats it in moderate samples, and the fitted point
genuinely attains a higher likelihood than the truth.

Treat \eqn{\hat\rho} as informative only in large samples, and compare against
an independent fit (\code{\link{sfm}}) before reading anything into it.

\bold{And below a few hundred observations, the independent fit is often the better
estimate, even when the dependence is real.} Fitting the true copula gives a nearly
unbiased but very noisy \eqn{\hat\sigma_U}; ignoring the copula gives a precise but
biased one. RMSE of \eqn{\hat\sigma_U} (truth 1.0) on Gaussian-copula data, 25
replications:

\tabular{lrrr}{
design \tab \eqn{n} \tab true copula \tab independence \cr
\eqn{\rho = 0.5}  \tab 400  \tab 0.431 \tab \bold{0.240} \cr
\eqn{\rho = 0.5}  \tab 1000 \tab \bold{0.151} \tab 0.220 \cr
\eqn{\rho = -0.5} \tab 400  \tab 0.251 \tab \bold{0.196} \cr
\eqn{\rho = -0.5} \tab 1000 \tab \bold{0.175} \tab 0.203
}

The crossover sits between \eqn{n = 400} and \eqn{n = 1000}. Below it the variance
cost of estimating \eqn{\rho} jointly with \eqn{\sigma_U} exceeds the bias it
removes, so plain \code{\link{sfm}} wins on RMSE; above it \code{copsfm} wins. The
independence bias does not shrink with \eqn{n} (about 22\% of \eqn{\sigma_U}, since
it is misspecification rather than noise), while the copula fit's RMSE falls as it
should.
}

\subsection{Which densities are offered}{
Only densities that could be verified are offered. Each is checked in
\code{test-copsfm.R}: it integrates to 1 over the unit square, and it returns
exactly 1 at the independence parameter. Frank, Clayton, Gumbel and Joe, whose
densities concentrate in a corner where the integral check is loose, are also
checked against the second mixed partial of their own CDF, a test a wrong
formula cannot pass. The rotations are those same densities reflected.
}
}
\value{
An object of class \code{"sfareg"}, with \code{copula}, \code{copula_par}
(\code{NA} when \code{copula = "independent"}), \code{udist}, \code{vdist} and
\code{alpha_v} alongside the usual components, and for \code{udist =
"tnormal"} or \code{"gamma"} \code{shape_u} (\code{mu} or the shape) and
\code{shape_u_at_bound}, which is \code{TRUE}, with a warning, when the data do
not determine it. \code{jlms} is
\eqn{E[u \mid \varepsilon]} and \code{exp_u_hat} is
\eqn{E[e^{-u} \mid \varepsilon]}, both by the same quadrature the likelihood
used; \code{efficiency} is \code{exp(-jlms)}, which is what this function has
always returned under that name and is \emph{not} the Battese--Coelli
predictor.
\item{data}{The \code{data} argument as supplied, so that \code{fitted()}, \code{residuals()}, \code{predict()} and \code{efficiency(logDepVar = FALSE)} do not have to find it again, which fails once it is out of scope (for example, a fit made inside a function from a formula built outside it). \code{NULL} when no \code{data} was given.}
}
\references{
Smith, M. D. (2008). Stochastic frontier models with dependent error
components. \emph{The Econometrics Journal}, \bold{11}(1), 172--192.

Bonanno, G. and Domma, F. (2022). Analytical derivations of new specifications
for stochastic frontiers with applications. \emph{Mathematics}, \bold{10}(20),
3876.
}
\seealso{\code{\link{sfm}} for the independent case.}
\examples{
\donttest{
set.seed(4)
## n_nodes = 64 rather than the default 128 loosens the quadrature's target to
## 1e-8 per observation, ample here, and this is the slowest entry point.
n   <- 600
x1  <- rnorm(n); x2 <- rnorm(n)
z1  <- rnorm(n); z2 <- 0.6 * z1 + sqrt(1 - 0.6^2) * rnorm(n)
y   <- 0.5 + 0.8 * x1 - 0.4 * x2 + 0.4 * z1 - qnorm((1 + pnorm(z2)) / 2)
dat <- data.frame(y = y, x1 = x1, x2 = x2)

fit <- copsfm(y ~ x1 + x2, data = dat, n_nodes = 64)
fit$out
}
}
\keyword{models}
