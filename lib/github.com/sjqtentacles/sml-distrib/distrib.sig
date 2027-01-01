(* distrib.sig

   Probability distributions with pdf, cdf, and pure sampling via sml-prng.

   All sampling is referentially transparent: `sample` threads generator state.
   The default `Distrib` structure uses SplitMix64.

   Every function raises `Domain` when its parameter record is invalid.

   Accuracy. Errors below are relative, measured against mpmath.

   - sf, logPdf, quantile, the moments and entropy of every distribution, and
     pdf and cdf of those other than Normal, Gamma, Beta, Poisson and
     Binomial: about 1e-14 in the body of the distribution and 2e-12 at
     worst in tails down to 1e-300, for shape parameters, degrees of freedom,
     counts and rates from 1e-16 to 1e4. Above that the error grows, to about
     1e-10 at 2e9, the largest value these were designed for. (logPdf and
     entropy: relative to 1 + |result|. quantile: in terms of the tail
     probability it gives back, as far as the nearest reals to x allow.)
     Results or tails below 2.2e-308 are subnormal and have fewer digits.
   - pdf and cdf of Normal, Gamma, Beta, Poisson and Binomial use older
     kernels, kept so that their results never change: about 1e-11 at
     ordinary parameters and 1e-9 near 1e5. Gamma.cdf and Beta.cdf lose
     digits as a shape falls, with an error near 1e-16 / shape (1e-3 at
     1e-13), and stop converging above a shape of about 2.5e9. Where such a
     cdf matters, 1 - sf is the better value. *)

(* What every continuous distribution provides. *)
signature CONTINUOUS =
sig
  type rng
  type param

  val pdf    : param -> real -> real
  (* ln (pdf x) without forming pdf x, so it stays finite where pdf
     underflows; ~inf where pdf is 0. *)
  val logPdf : param -> real -> real
  val cdf    : param -> real -> real
  (* The survival function P(X > x). Where it is the small tail it is not
     formed as 1 - cdf, so it keeps its digits, at small shapes too. *)
  val sf     : param -> real -> real
  (* The x with cdf x = q, found from whichever of cdf x = q and
     sf x = 1 - q is the smaller tail. Raises Domain unless 0 <= q <= 1; q = 0
     and q = 1 give the ends of the support (infinite where the support is).
     An x too small for a real comes back as 0 and one too large as an
     infinity; for Beta an x within 2^-54 of 1 comes back as 1. Raises Domain
     for a Gamma, Beta or Poisson-type shape above 2e9, or degrees of freedom
     above 4e9. *)
  val quantile : param -> real -> real

  val sample  : param -> rng -> real * rng
  (* n draws in order: the same values and final state as n calls of
     `sample`. Raises Domain if n < 0. *)
  val sampleN : param -> int -> rng -> real list * rng

  (* A moment that is infinite is reported as +inf and one that does not
     exist as NaN. Skewness and kurtosis do not exist when the variance is
     infinite; with a finite variance a divergent one is +inf (or NaN for the
     skewness of StudentT, whose two tails diverge with opposite signs).
     kurtosis is the excess kurtosis (0 for a normal). *)
  val mean     : param -> real
  val variance : param -> real
  val skewness : param -> real
  val kurtosis : param -> real
  (* differential entropy, in nats *)
  val entropy  : param -> real
  val mode     : param -> real
  (* the smallest interval carrying all the mass; the ends may be infinite *)
  val support  : param -> real * real
end

(* What every integer-valued distribution provides. `pdf` is the probability
   mass function. *)
signature DISCRETE =
sig
  type rng
  type param

  val pdf    : param -> int -> real
  val logPdf : param -> int -> real
  (* P(X <= k) *)
  val cdf    : param -> int -> real
  (* P(X > k); where it is the small tail it is not formed as 1 - cdf *)
  val sf     : param -> int -> real
  (* The smallest k with cdf k >= q; q = 0 and q = 1 give the ends of the
     support. For q > 1/2 this is decided as sf k <= 1 - q, which stays exact
     where the rounded cdf has reached 1. A q equal to the value `cdf k`
     returned gives k back, provided q <= 1 - 1e-10 and the mass at k is not
     lost in the rounding of q. Where q is within rounding of a cdf value the
     rounded `cdf` decides, so an exact tie can go one k up. Raises Domain
     unless 0 <= q <= 1, and also when the answer is infinite (q = 1 on an
     unbounded support) or above 2^31 - 1. *)
  val quantile : param -> real -> int

  val sample  : param -> rng -> int * rng
  val sampleN : param -> int -> rng -> int list * rng

  (* skewness and kurtosis (excess) are NaN when the variance is 0 *)
  val mean     : param -> real
  val variance : param -> real
  val skewness : param -> real
  val kurtosis : param -> real
  (* Shannon entropy, in nats *)
  val entropy  : param -> real
  val mode     : param -> int
  (* lowest and highest value with positive mass; NONE: unbounded above.
     Parameters that leave a single possible value give that value twice, and
     zero weights at either end of a Categorical are left out. *)
  val support  : param -> int * int option
end

signature DISTRIB =
sig
  type rng

  exception Domain of string

  (* pdf is 0 outside the open interval of the support and at its ends, for
     Gamma and Beta as for the distributions built on them (ChiSquare, FDist,
     LogNormal). *)

  structure Normal : CONTINUOUS
    where type rng = rng
    where type param = { mu : real, sigma : real }

  structure Gamma : CONTINUOUS
    where type rng = rng
    where type param = { shape : real, scale : real }

  structure Beta : CONTINUOUS
    where type rng = rng
    where type param = { alpha : real, beta : real }

  (* Poisson.sample raises Domain for lambda > 2e9: a draw might not fit a
     32-bit int. *)
  structure Poisson : DISCRETE
    where type rng = rng
    where type param = { lambda : real }

  structure Binomial :
  sig
    include DISCRETE
    (* The same law as `sample`, drawn from a different stream in O(1)
       expected uniforms instead of n: inversion when n min (p, 1 - p) < 10,
       Hormann's BTRS rejection otherwise. *)
    val sampleFast  : param -> rng -> int * rng
    val sampleFastN : param -> int -> rng -> int list * rng
  end
    where type rng = rng
    where type param = { n : int, p : real }

  (* lo < hi, both finite *)
  structure Uniform : CONTINUOUS
    where type rng = rng
    where type param = { lo : real, hi : real }

  (* rate > 0; the support is [0, inf) and pdf 0 = rate *)
  structure Exponential : CONTINUOUS
    where type rng = rng
    where type param = { rate : real }

  (* exp of a Normal (mu, sigma) *)
  structure LogNormal : CONTINUOUS
    where type rng = rng
    where type param = { mu : real, sigma : real }

  (* df > 0, not necessarily an integer *)
  structure ChiSquare : CONTINUOUS
    where type rng = rng
    where type param = { df : real }

  structure StudentT : CONTINUOUS
    where type rng = rng
    where type param = { df : real }

  (* Fisher-Snedecor F with d1 and d2 degrees of freedom, both > 0 *)
  structure FDist : CONTINUOUS
    where type rng = rng
    where type param = { d1 : real, d2 : real }

  structure Bernoulli : DISCRETE
    where type rng = rng
    where type param = { p : real }

  (* Failures before the first success, 0 < p <= 1. sample raises Domain for
     p < 2e-8: a draw might not fit a 32-bit int. *)
  structure Geometric : DISCRETE
    where type rng = rng
    where type param = { p : real }

  (* Failures before the r-th success, r > 0 real, 0 < p <= 1. sample raises
     Domain when its internal Poisson mean exceeds 2e9, and entropy for
     p < 1e-300 with r < 1. *)
  structure NegBinomial : DISCRETE
    where type rng = rng
    where type param = { r : real, p : real }

  (* Marked items among `draws` taken without replacement from `total` items
     of which `successes` are marked. cdf, sf, quantile and sample cost time
     proportional to the size of the support. *)
  structure Hypergeometric : DISCRETE
    where type rng = rng
    where type param = { total : int, successes : int, draws : int }

  (* every integer in [lo, hi], lo <= hi *)
  structure DiscreteUniform : DISCRETE
    where type rng = rng
    where type param = { lo : int, hi : int }

  (* Index k of a non-empty vector of finite non-negative weights with a
     positive sum, drawn with probability weight k / sum. Each function taking
     the weights costs O(length); `prepare` builds a Walker/Vose alias table
     once, after which `sampleWith` is O(1). *)
  structure Categorical :
  sig
    include DISCRETE
    type table
    val prepare     : param -> table
    val sampleWith  : table -> rng -> int * rng
    val sampleWithN : table -> int -> rng -> int list * rng
  end
    where type rng = rng
    where type param = real vector
end
