(* distrib.sml — distributions as a functor over RANDOM. *)

functor DistribFn (R : RANDOM) :> DISTRIB where type rng = R.state =
struct
  type rng = R.state
  exception Domain of string

  val pi = Math.pi

  (* Written as `not (valid)` so that a NaN parameter is rejected too. *)
  fun checkFinite name x =
    if Real.isFinite x then () else raise Domain (name ^ " must be finite")

  fun checkPos name x =
    if x > 0.0 then checkFinite name x
    else raise Domain (name ^ " must be positive")

  fun checkNonNeg name x =
    if x >= 0.0 then checkFinite name x
    else raise Domain (name ^ " must be non-negative")

  fun checkProb p =
    if p >= 0.0 andalso p <= 1.0 then ()
    else raise Domain "p must be in [0,1]"

  (* ---- special functions ---- *)

  local
    val g = 7.0
    val c =
      [ 0.99999999999980993, 676.5203681218851, ~1259.1392167224028,
        771.32342877765313, ~176.61502916214059, 12.507343278686905,
        ~0.13857109526572012, 9.9843695780195716E~6, 1.5056327351493116E~7 ]
  in
    fun gammaln z0 =
      let
        val z = z0 - 1.0
        val (a, _) =
          List.foldl (fn (ci, (acc, i)) =>
            if i = 0 then (ci, 1) else (acc + ci / (z + real i), i + 1))
            (0.0, 0) c
        val tt = z + g + 0.5
      in 0.5 * Math.ln (2.0 * pi) + (z + 0.5) * Math.ln tt - tt + Math.ln a end
  end

  (* Clamp a probability that rounding took past 1. Not Real.min, which would
     turn a NaN into 1. *)
  fun atMost1 p = if p > 1.0 then 1.0 else p

  fun betacf (a, b, x) =
    let
      (* convergence takes O(sqrt (max (a, b))) steps *)
      val maxIt = Real.min (200.0 + 20.0 * Math.sqrt (Real.max (a, b)), 1.0E6)
      val epsCf = 3.0E~12
      val fpmin = 1.0E~300
      val qab = a + b
      val qap = a + 1.0
      val qam = a - 1.0
      fun guard d = if Real.abs d < fpmin then fpmin else d
      fun loop (m, c, d, h) =
        if real m > maxIt then h
        else
          let
            val rm = real m
            val aa1 = rm * (b - rm) * x / ((qam + 2.0 * rm) * (a + 2.0 * rm))
            val d1 = guard (1.0 + aa1 * d)
            val c1 = guard (1.0 + aa1 / c)
            val d1' = 1.0 / d1
            val h1 = h * d1' * c1
            val aa2 =
              ~((a + rm) * (qab + rm) * x / ((a + 2.0 * rm) * (qap + 2.0 * rm)))
            val d2 = guard (1.0 + aa2 * d1')
            val c2 = guard (1.0 + aa2 / c1)
            val del = (1.0 / d2) * c2
            val h2 = h1 * del
          in if Real.abs (del - 1.0) < epsCf then h2 else loop (m + 1, c2, 1.0 / d2, h2) end
      val d0 = guard (1.0 - qab * x / qap)
    in loop (1, 1.0, 1.0 / d0, 1.0 / d0) end

  fun betai (a, b, x) =
    if x <= 0.0 then 0.0
    else if x >= 1.0 then 1.0
    else
      let
        val bt = Math.exp (gammaln (a + b) - gammaln a - gammaln b
                         + a * Math.ln x + b * Math.ln (1.0 - x))
      in
        if x < (a + 1.0) / (a + b + 2.0)
        then bt * betacf (a, b, x) / a
        else 1.0 - bt * betacf (b, a, 1.0 - x) / b
      end

  (* Regularised incomplete gammas (P(a,x), Q(a,x)), P = gamma(a,x)/Gamma(a) and
     Q = 1 - P, via the series for P when x < a+1 and the Lentz continued
     fraction for Q when x >= a+1 (Numerical Recipes "gammp"/"gammq"). Both are
     returned so that a small upper tail is not lost by computing 1 - P. *)
  fun gammaincPQ (a, x) =
    if x <= 0.0 then (0.0, 1.0)
    else if x > Real.maxFinite then (1.0, 0.0)
    else
      let
        val gln = gammaln a
        val fpmin = 1.0E~300
        val tol = 1.0E~15
        (* both expansions take O(sqrt a) steps near x = a *)
        val maxIt = Real.min (1000.0 + 20.0 * Math.sqrt a, 1.0E6)
      in
        if x < a + 1.0 then
          (* power series: P = e^{-x} x^a / Gamma(a) * sum_{n>=0} x^n / (a(a+1)..(a+n)) *)
          let
            fun loop (sum, term, ap, n) =
              if real n > maxIt then sum
              else
                let val ap'   = ap + 1.0
                    val term' = term * x / ap'
                    val sum'  = sum + term'
                in if Real.abs term' < Real.abs sum' * tol then sum'
                   else loop (sum', term', ap', n + 1) end
            val s0 = 1.0 / a
            val s  = loop (s0, s0, a, 0)
            val p  = atMost1 (s * Math.exp (~x + a * Math.ln x - gln))
          in (p, 1.0 - p) end
        else
          (* continued fraction for Q(a,x); P = 1 - Q *)
          let
            fun guard d = if Real.abs d < fpmin then fpmin else d
            fun loop (b, c, d, h, i) =
              if real i > maxIt then h
              else
                let val an   = ~(real i) * (real i - a)
                    val b'   = b + 2.0
                    val d'   = 1.0 / guard (an * d + b')
                    val c'   = guard (b' + an / c)
                    val del  = d' * c'
                    val h'   = h * del
                in if Real.abs (del - 1.0) < tol then h' else loop (b', c', d', h', i + 1) end
            val b0 = x + 1.0 - a
            val d0 = 1.0 / b0
            val q  = Math.exp (~x + a * Math.ln x - gln) * loop (b0, 1.0 / fpmin, d0, d0, 1)
            val q  = atMost1 q
          in (1.0 - q, q) end
      end

  (* f 0 + f 1 + ... + f k *)
  fun sumTo (f : int -> real) k =
    let fun go (i, acc) = if i > k then acc else go (i + 1, acc + f i)
    in go (0, 0.0) end

  fun gammaCdf k scale x =
    if x <= 0.0 then 0.0
    else #1 (gammaincPQ (k, x / scale))

  (* Standard normal cdf. erfc y = Q(1/2, y^2) for y >= 0, so each tail is
     computed directly instead of as 1 - erf, which cancels to 0. *)
  fun stdNormalCdf z =
    let val tail = 0.5 * #2 (gammaincPQ (0.5, 0.5 * z * z))
    in if z > 0.0 then 1.0 - tail else tail end

  (* ---- helpers for logPdf, sf, quantile, moments and the later
     distributions. Everything above this line, and every pdf, cdf and sample
     that existed before these were added, is untouched. ---- *)

  (* Stops a small function from being inlined into its callers. Poly/ML
     5.9.2 on arm64 fails ("InternalError: asFPReg raised while compiling")
     on a caller that holds several real results while the range tests of
     further inlined moment functions run, so the moments of every structure
     are rebound through this. *)
  fun opaque (f : 'a -> 'b) : 'a -> 'b = ! (ref f)

  val nan = Real.posInf - Real.posInf
  val posInf = Real.posInf
  val negInf = Real.negInf
  val lnSqrt2Pi = 0.5 * Math.ln (2.0 * pi)
  (* 2^31 - 1: integer results are kept in the 32-bit range on every compiler *)
  val intCap = 1073741823 * 2 + 1

  fun checkQ q =
    if q >= 0.0 andalso q <= 1.0 then ()
    else raise Domain "q must be in [0,1]"

  (* The range the quantiles were checked over. Beyond it the cdfs of Gamma,
     Beta, Poisson and Binomial, whose kernels stop converging once a shape
     parameter passes about 2.5e9, could not confirm a quantile, so it is
     refused. *)
  fun checkSearchable name x =
    if x <= 2.0E9 then ()
    else raise Domain (name ^ " must be at most 2e9 for quantile")

  fun ratio (a, b) = if b > 0.0 then a / b else nan
  fun xlogx p = if p > 0.0 then p * Math.ln p else 0.0

  (* ln (1 + x) and exp x - 1 without cancellation near 0, by Kahan's device
     (W. Kahan, "Branch cuts for complex elementary functions", 1987); the
     Basis Library has neither. *)
  fun log1p x =
    let val u = 1.0 + x
    in
      if Real.== (u, 1.0) then x
      else if Real.isFinite u then Math.ln u * x / (u - 1.0)
      else Math.ln u
    end

  fun expm1 x =
    let val u = Math.exp x
    in
      if Real.== (u, 1.0) then x
      else if x < ~0.7 then u - 1.0   (* no cancellation, and never below ~1 *)
      else if Real.isFinite u then (u - 1.0) * x / Math.ln u
      else u
    end

  (* Coefficients highest degree first. *)
  fun horner cs x = List.foldl (fn (c, acc) => acc * x + c) 0.0 cs

  (* Digamma for x > 0: recurrence up to x >= 10, then the asymptotic series
     (Abramowitz and Stegun 6.3.18) through the x^-14 term. The series is a
     Horner loop over a list rather than one nested expression, which the
     Poly/ML arm64 code generator cannot compile ("asFPReg"). *)
  val digammaCs =
    [ 1.0 / 12.0, ~691.0 / 32760.0, 1.0 / 132.0, ~1.0 / 240.0,
      1.0 / 252.0, ~1.0 / 120.0, 1.0 / 12.0 ]
  fun digamma x0 =
    let
      fun shift (x, acc) =
        if x < 10.0 then shift (x + 1.0, acc - 1.0 / x) else (x, acc)
      val (x, acc) = shift (x0, 0.0)
      val r = 1.0 / (x * x)
    in acc + Math.ln x - 0.5 / x - r * horner digammaCs r end

  (* Standard normal quantile: Wichura, "Algorithm AS 241: The percentage
     points of the normal distribution", Applied Statistics 37 (1988), routine
     PPND16 (relative error about 1e-16). The coefficients are the published
     20-digit ones, each written as the shortest decimal that reads back as
     the same double: Poly/ML 5.9.2 reads three of the 20-digit forms one ulp
     off, which would make the two compilers disagree in the last bit. *)
  local
    val a = [ 2509.0809287301227, 33430.57558358813,
              67265.7709270087, 45921.95393154987,
              13731.69376550946, 1971.5909503065513,
              133.14166789178438, 3.3871328727963665 ]
    val b = [ 5226.495278852854, 28729.085735721943,
              39307.89580009271, 21213.794301586597,
              5394.196021424751, 687.1870074920579,
              42.31333070160091, 1.0 ]
    val c = [ 0.0007745450142783414, 0.022723844989269184,
              0.2417807251774506, 1.2704582524523684,
              3.6478483247632045, 5.769497221460691,
              4.630337846156546, 1.4234371107496835 ]
    val d = [ 1.0507500716444169E~9, 0.0005475938084995345,
              0.015198666563616457, 0.14810397642748008,
              0.6897673349851, 1.6763848301838038,
              2.053191626637759, 1.0 ]
    val e = [ 2.0103343992922881E~7, 2.7115555687434876E~5,
              0.0012426609473880784, 0.026532189526576124,
              0.29656057182850487, 1.7848265399172913,
              5.463784911164114, 6.657904643501103 ]
    val f = [ 2.0442631033899397E~15, 1.421511758316446E~7,
              1.8463183175100548E~5, 0.0007868691311456133,
              0.014875361290850615, 0.1369298809227358,
              0.599832206555888, 1.0 ]
    fun central q =
      let val r = 0.180625 - q * q in q * horner a r / horner b r end
    fun tail r =
      if r <= 5.0 then
        let val t = r - 1.6 in horner c t / horner d t end
      else
        let val t = r - 5.0 in horner e t / horner f t end
  in
    fun stdNormalQuantile p =
      if p <= 0.0 then negInf
      else if p >= 1.0 then posInf
      else
        let val q = p - 0.5
        in
          if Real.abs q <= 0.425 then central q
          else if q < 0.0 then ~(tail (Math.sqrt (~(Math.ln p))))
          else tail (Math.sqrt (~(Math.ln (1.0 - p))))
        end
  end

  (* ---- accurate kernels for the functions added later. The log-gamma above
     is good to about 1e-15 absolute per call, but differences of it lose
     everything when a parameter is tiny or huge, and the incomplete gamma
     and beta above form one tail as 1 minus the other. What follows avoids
     both; the older functions keep the older kernels, so their results do not
     change. ---- *)

  (* (-1)^k (zeta k - 1) / k for k = 28 down to 2 and 1 - Euler's gamma,
     computed with mpmath: the series of ln Gamma (2 + x), |x| < 2
     (Abramowitz and Stegun 6.1.33 shifted by one). *)
  local
    val cs = [ 1.330476437424449E~10, ~2.7595228851242334E~10,
               5.731367241678862E~10, ~1.1921401405860912E~9,
               2.4836745438024785E~9, ~5.183475041970047E~9,
               1.0838659214896955E~8, ~2.2711094608943164E~8,
               4.7698101693639804E~8, ~1.0043224823968099E~7,
               2.1207184805554665E~7, ~4.492469198764566E~7,
               9.55141213040742E~7, ~2.039215753801366E~6,
               4.374866789907488E~6, ~9.439488275268397E~6,
               2.050721277567069E~5, ~4.492623673813314E~5,
               9.945751278180853E~5, ~0.00022315475845357939,
               0.0005096695247430425, ~0.001192753911703261,
               0.0028905103307415234, ~0.007385551028673986,
               0.020580808427784546, ~0.0673523010531981,
               0.3224670334241132, 0.42278433509846713 ]
    val stirlingCs = [ 1.0 / 156.0, ~691.0 / 360360.0, 1.0 / 1188.0,
                       ~1.0 / 1680.0, 1.0 / 1260.0, ~1.0 / 360.0, 1.0 / 12.0 ]
  in
    (* ln Gamma (2 + x), |x| <= 1/2 *)
    fun lnGamma2p x = x * horner cs x
    (* ln Gamma (z) - ((z - 1/2) ln z - z + ln sqrt (2 pi)) for z >= 10 *)
    fun stirlingTail z = let val w = 1.0 / z in w * horner stirlingCs (w * w) end
    (* stirlingTail (b + a) - stirlingTail b without cancellation: the divided
       difference of the polynomial, by Horner's rule on both at once *)
    fun stirlingTailDiff (b, a) =
      let
        val w0 = 1.0 / b
        val w1 = 1.0 / (b + a)
        val dw = ~(a * w0 * w1)
        val x0 = w0 * w0
        val x1 = w1 * w1
        val (p0, dd) =
          List.foldl (fn (c, (p, d)) => (p * x0 + c, d * x1 + p))
                     (0.0, 0.0) stirlingCs
        (* q (x1) - q (x0) = (x1 - x0) dd, x1 - x0 = dw (w0 + w1) *)
        val dq = dw * (w0 + w1) * dd
      in dw * p0 + w1 * dq end
  end

  (* ln Gamma (1 + x) for x >= -1/2, with full relative accuracy near its
     zeros at 0 and 1 *)
  fun lnGamma1p x =
    if x <= 0.5 then lnGamma2p x - log1p x
    else if x <= 1.5 then lnGamma2p (x - 1.0)
    else if x < 9.0 then
      let
        fun down (z, prod) =
          if z <= 2.5 then (z, prod) else down (z - 1.0, prod * (z - 1.0))
        val (z, prod) = down (1.0 + x, 1.0)
      in lnGamma2p (z - 2.0) + Math.ln prod end
    else
      let val z = 1.0 + x
      in (z - 0.5) * Math.ln z - z + lnSqrt2Pi + stirlingTail z end
  (* ln Gamma z, z > 0 *)
  fun lnGamma z =
    if z <= 0.5 then lnGamma1p z - Math.ln z else lnGamma1p (z - 1.0)

  (* The same correction for any z > 0: ln Gamma (1 + z)
     = (z + 1/2) ln z - z + ln sqrt (2 pi) + stirlingError z. *)
  fun stirlingError z =
    if z >= 10.0 then stirlingTail z
    else lnGamma1p z - (z + 0.5) * Math.ln z + z - lnSqrt2Pi

  (* ln (1 + u) - u. Near 0 from ln (1 + u) = 2 artanh s, s = u / (2 + u),
     which gives -u s + 2 s^3 (1/3 + s^2/5 + s^4/7 + ...). Elsewhere from
     lnr = ln (1 + u), which the caller may know better than 1 + u shows. *)
  local
    val cs = List.tabulate (17, fn i => 1.0 / real (35 - 2 * i))
  in
    fun lnMinus (u, lnr : unit -> real) =
      if u > ~0.4 andalso u < 0.6 then
        let val s = u / (2.0 + u)
            val t = s * s
        in 2.0 * s * t * horner cs t - u * s end
      else lnr () - u
  end

  (* ln (Gamma (b + a) / Gamma b) for b > 0, a >= 0, accurate relative to the
     result however small a is or large b is *)
  fun lnGammaRatio (b, a) =
    let
      fun ln1pRatio b =
        let val u = a / b
        in if Real.isFinite u then log1p u else Math.ln a - Math.ln b end
      fun shift (b, acc) =
        if b < 10.0 then shift (b + 1.0, acc - ln1pRatio b) else (b, acc)
      val (b, acc) = shift (b, 0.0)
      val u = a / b
      val l = log1p u
    in
      acc + b * lnMinus (u, fn () => l) - 0.5 * l + a * Math.ln (b + a)
      + stirlingTailDiff (b, a)
    end

  (* a ln (x / a) + a - x <= 0 for a, x > 0, without cancellation; lnx = ln x
     counts where x has underflowed *)
  fun lnPoissonPeak (a, x, lnx) =
    let
      fun lnr () =
        let val r = x / a
        in if r > 1.0E~290 then Math.ln r else lnx - Math.ln a end
    in a * lnMinus ((x - a) / a, lnr) end

  (* ln (x^a e^-x / Gamma (a + 1)) for a >= 0, given lnx = ln x as well, which
     may be finite where x has underflowed. Above a = 1 it is Loader's
     saddle-point form ("Fast and accurate computation of binomial
     probabilities", 2000), whose terms do not cancel. *)
  fun lnPoissonTerm (a, x, lnx) =
    if a <= 0.0 then ~x
    else if a < 1.0 then a * lnx - x - lnGamma1p a
    else if x > Real.maxFinite then negInf
    else
      lnPoissonPeak (a, x, lnx) - stirlingError a - 0.5 * Math.ln a - lnSqrt2Pi

  (* ln (Gamma (a + b + 1) / (Gamma (a + 1) Gamma (b + 1)) x^a y^b) for
     a, b >= 0 and y = 1 - x; lnx and lny may be finite where x or y has
     underflowed. Loader's form again, with b x - a y for the distance from
     the mean so that neither x nor y near 1 costs digits. *)
  fun lnBinomialTerm (a, b, x, y, lnx, lny) =
    if a <= 0.0 then (if b <= 0.0 then 0.0 else b * lny)
    else if b <= 0.0 then a * lnx
    else if a < 1.0 orelse b < 1.0 then
      let val s = Real.min (a, b)
          val l = Real.max (a, b)
      in a * lnx + b * lny + (lnGammaRatio (l, s) + log1p (s / l) - lnGamma1p s)
      end
    else
      let
        val n = a + b
        val d = b * x - a * y
        fun part (c, d, x, lnx) =
          let
            fun lnr () =
              let val r = n / c * x
              in if r > 1.0E~290 then Math.ln r
                 else Math.ln (n / c) + lnx end
          in c * lnMinus (d / c, lnr) end
        val main = part (a, d, x, lnx) + part (b, ~d, y, lny)
        val corr = stirlingError n - stirlingError a - stirlingError b
      in main + corr - 0.5 * Math.ln (a * (b / n)) - lnSqrt2Pi end

  (* (P (a, x), Q (a, x), x^a e^-x / Gamma a), each tail to its own relative
     accuracy. lnx = ln x, which may be finite where x is 0 or infinite. The
     third component is dP / d ln x. *)
  fun gammaTails (a, x, lnx) =
    if Real.isNan x then (x, x, x)
    else
      let
        val lt = lnPoissonTerm (a, x, lnx)
        val term = Math.exp lt
        val dens = a * term
        (* P = term (1 + x/(a+1) + x^2/((a+1)(a+2)) + ...), x < a + 1 *)
        fun series () =
          let
            fun loop (sum, t, ap) =
              let val ap = ap + 1.0
                  val t = t * x / ap
                  val sum' = sum + t
              in if t <= 1.0E~18 * sum' then sum' else loop (sum', t, ap) end
          in atMost1 (term * loop (1.0, 1.0, a)) end
        (* Q = dens * continued fraction, by the modified Lentz method *)
        fun fraction () =
          let
            fun guard d = if Real.abs d < 1.0E~300 then 1.0E~300 else d
            fun loop (b, c, d, h, i) =
              if i > 200000 then h
              else
                let val an = ~(real i) * (real i - a)
                    val b = b + 2.0
                    val d = 1.0 / guard (an * d + b)
                    val c = guard (b + an / c)
                    val del = d * c
                    val h = h * del
                in if Real.abs (del - 1.0) < 1.0E~15 then h
                   else loop (b, c, d, h, i + 1) end
            val b0 = x + 1.0 - a
          in atMost1 (dens * loop (b0, 1.0E300, 1.0 / b0, 1.0 / b0, 1)) end
        (* Q for a < 1, x < 1, where 1 - P would cancel for small a:
           1 - x^a / Gamma (1 + a) (1 + a sum_(k>=1) (-x)^k / ((a + k) k!)) *)
        fun smallQ () =
          let
            val l = a * lnx - lnGamma1p a
            fun loop (k, t, sum) =
              let val t = ~(t * x / k)
                  val s = t / (a + k)
                  val sum' = sum + s
              in if Real.abs s <= 1.0E~18 * Real.abs sum' orelse k > 60.0
                 then sum' else loop (k + 1.0, t, sum') end
          in ~(expm1 l) - Math.exp l * a * loop (1.0, 1.0, 0.0) end
        (* Temme's uniform expansion for large a (DLMF 8.12): a normal tail
           plus a correction whose first two terms leave a relative error
           below 1e-13 for a >= 1e6. *)
        fun uniform () =
          let
            val mu = (x - a) / a
            val half = ~(lnPoissonPeak (a, x, lnx))
            val z = (if mu < 0.0 then ~1.0 else 1.0) * Math.sqrt (2.0 * half)
            val eta = z / Math.sqrt a
            val c0 =
              if Real.abs eta < 0.01 then
                horner [ 0.0003527336860670194, 0.0011574074074074073,
                         ~0.014814814814814815, 1.0 / 12.0, ~1.0 / 3.0 ] eta
              else 1.0 / mu - 1.0 / eta
            val c1 = ~1.0 / 540.0 - eta / 288.0
            val r = Math.exp (~half - lnSqrt2Pi) / Math.sqrt a * (c0 + c1 / a)
          in
            if half > 1000.0 then (if mu < 0.0 then (0.0, 1.0) else (1.0, 0.0))
            else (atMost1 (stdNormalCdf z - r), atMost1 (stdNormalCdf (~z) + r))
          end
        fun pos p = if p < 0.0 then 0.0 else p
      in
        if a >= 1.0E6 then
          (if x > Real.maxFinite then (1.0, 0.0, 0.0)
           else let val (p, q) = uniform () in (pos p, pos q, dens) end)
        else if x >= 1.0 andalso (a < 1.0 orelse x >= a + 1.0) then
          (if x > Real.maxFinite then (1.0, 0.0, 0.0)
           else let val q = fraction () in (1.0 - q, q, dens) end)
        else
          let val p = series ()
          in (p, if a < 1.0 then pos (smallQ ()) else 1.0 - p, dens) end
      end

  (* (I_x (a, b), I_y (b, a), x^a y^b / B (a, b)) for y = 1 - x: both tails
     of the regularised incomplete beta, each to its own relative accuracy.
     lnx and lny may be finite where x or y has underflowed. The third
     component is the derivative by ln (x / y). *)
  fun betaTails (a, b, x, y, lnx, lny) =
    if Real.isNan x then (x, x, x)
    else if x * (b + 1.0) > y * (a + 1.0) then
      (* above the mean, near enough: x > (a + 1) / (a + b + 2) *)
      let val (q, p, d) = betaBelow (b, a, y, x, lny, lnx) in (p, q, d) end
    else betaBelow (a, b, x, y, lnx, lny)
  and betaBelow (a, b, x, y, lnx, lny) =
    let
      (* x^a y^b / (a B (a, b)) *)
      val t = Math.exp (lnBinomialTerm (a, b, x, y, lnx, lny)) * (b / (a + b))
      val p = atMost1 (t * a / betaFraction (a, b, x, y))
      val q =
        if a >= 1.0 orelse p <= 0.5 then 1.0 - p
        else
          (* 1 - x^a / (a B (a, b)) (1 + a sum_(n>=1) (1-b)_n x^n / (n! (a+n)))
             where 1 - p would cancel *)
          let
            val l = a * lnx + lnGammaRatio (b, a) - lnGamma1p a
            fun loop (n, c, sum) =
              let val c = c * ((n - b) / n) * x
                  val s = c / (a + n)
                  val sum' = sum + s
              in if Real.abs s <= 1.0E~18 * Real.abs sum' orelse n > 2000.0
                 then sum' else loop (n + 1.0, c, sum') end
            val q = ~(expm1 l) - Math.exp l * a * loop (1.0, 1.0, 0.0)
          in if q < 0.0 then 0.0 else q end
    in (p, q, a * t) end
  (* x^a y^b / (B (a, b) I_x (a, b)) for x below the mean: the continued
     fraction of Didonato and Morris ("Algorithm 708", ACM Trans. Math.
     Software 18, 1992, eq. 9), by the modified Lentz method. It takes the
     distance from the mean as a y - b x, so that x or y close to 1 costs no
     digits. *)
  and betaFraction (a, b, x, y) =
    let
      val maxIt = Real.min (500.0 + 20.0 * Math.sqrt (Real.max (a, b)), 1.0E6)
      fun guard d = if Real.abs d < 1.0E~300 then 1.0E~300 else d
      val d1 = a * y - b * x + 1.0
      fun loop (m, c, d, h) =
        if m > maxIt then h
        else
          let
            val am = a + 2.0 * m
            val e = m * ((b - m) * x / (am - 1.0))
            val m1 = m - 1.0   (* so that m = 1 leaves exactly a *)
            val an = (a + m1) * ((a + b + m1) * x / (am - 1.0)) * e
            val bn = m + e + (a + m) / (am + 1.0) * (d1 + m * (1.0 + y))
            val d = 1.0 / guard (bn + an * d)
            val c = guard (bn + an / c)
            val del = c * d
            val h = h * del
          in if Real.abs (del - 1.0) < 1.0E~15 then h
             else loop (m + 1.0, c, d, h) end
      val b0 = guard (a / (a + 1.0) * d1)
    in loop (1.0, b0, 0.0, b0) end

  (* betaTails at x = w / (1 + w), given lnw = ln w too, which may be finite
     where w is 0 or infinite. *)
  fun betaTailsOdds (a, b, w, lnw) =
    if Real.isNan w then (w, w, w)
    else if w <= 1.0 then
      let val l = log1p w
      in betaTails (a, b, w / (1.0 + w), 1.0 / (1.0 + w), lnw - l, ~l) end
    else
      let val v = if w > Real.maxFinite then 0.0 else 1.0 / w
          val l = log1p v
      in betaTails (a, b, 1.0 / (1.0 + v), v / (1.0 + v), ~l, ~lnw - l) end

  (* A wanted tail: the lower one P = p, or the upper one Q = q. *)
  datatype tail = Lower of real | Upper of real
  (* the smaller tail of cdf = q; 1 - q is exact for q > 1/2 *)
  fun tailOf q = if q <= 0.5 then Lower q else Upper (1.0 - q)

  (* The u in [lo, hi] at which tails u = (P, Q, dP/du) has the wanted tail,
     P increasing. Newton's method on the log of that tail, which is concave
     in u for the gamma and beta families in their log scales, kept inside a
     shrinking bracket. Every step that is not Newton's halves the bracket,
     so an end of [lo, hi] is approached when the root is beyond it. *)
  fun solveTail tails want (lo, hi) guess =
    let
      (* ln (p / q), accurate when they are close *)
      fun lnOver (p, q) =
        let val r = (p - q) / q
        in if Real.abs r < 0.5 then log1p r else Math.ln p - Math.ln q end
      (* (gap, slope): gap > 0 when u is above the root *)
      fun measure u =
        let val (p, q, d) = tails u
        in case want of
             Lower w => (lnOver (p, w), d / p)
           | Upper w => (~(lnOver (q, w)), d / q)
        end
      fun inside (u, lo, hi) = u > lo andalso u < hi
      fun loop (lo, hi, u, fuel) =
        if fuel = 0 then u
        else
          let
            val (gap, slope) = measure u
            val (lo, hi) = if gap < 0.0 then (u, hi) else (lo, u)
            val step = gap / slope
            val un = u - step
          in
            if Real.abs gap <= 3.0E~16 orelse
               Real.abs step <= 2.0E~16 * (1.0 + Real.abs u)
            then (if inside (un, lo, hi) then un else u)
            else if inside (un, lo, hi) then loop (lo, hi, un, fuel - 1)
            else
              let val um = lo + 0.5 * (hi - lo)
              in if inside (um, lo, hi) then loop (lo, hi, um, fuel - 1)
                 else u end
          end
      val start = if inside (guess, lo, hi) then guess else lo + 0.5 * (hi - lo)
    in loop (lo, hi, start, 200) end

  (* ln (w / (1 - w)) for the w at which I_w (a, b) has the wanted tail. The
     range +-3000 takes in every w, and every F or t value, a real can hold. *)
  fun betaLogit (a, b, want) =
    let
      fun tails u = betaTailsOdds (a, b, Math.exp u, u)
      fun lnp () = case want of Lower p => Math.ln p | Upper q => log1p (~q)
      fun lnq () = case want of Lower p => log1p (~p) | Upper q => Math.ln q
      val guess =
        if a >= 1.0 andalso b >= 1.0 then
          Math.ln (a / b)
          + (case want of Lower p => stdNormalQuantile p
                        | Upper q => ~(stdNormalQuantile q))
            * Math.sqrt (1.0 / a + 1.0 / b)
        else
          (* the leading power at whichever end it holds *)
          let val u = (lnp () - lnGammaRatio (b, a) + lnGamma1p a) / a
          in if u < 0.0 then u
             else ~((lnq () - lnGammaRatio (a, b) + lnGamma1p b) / b) end
    in solveTail tails want (~3000.0, 3000.0) guess end

  (* c * exp u, taken through logs when exp u alone leaves the real range *)
  fun scaleExp (c, u) =
    let val e = Math.exp u
    in if e > 1.0E~300 andalso e <= Real.maxFinite then c * e
       else Math.exp (Math.ln c + u) end

  (* f a + f (a + 1) + ... + f b; 0 when a > b. *)
  fun sumFromTo (f : int -> real) (a, b) =
    let
      fun go (i, acc) =
        let val acc' = acc + f i
        in if i >= b then acc' else go (i + 1, acc') end
    in if a > b then 0.0 else go (a, 0.0) end

  (* `cdf k` carries a rounding error, so q = cdf k and the accurate tails
     may disagree by that much about k. Where they agree to within it, the value
     `cdf` returns decides, so that quantile (cdf k) = k. Closer than 1e-10 to 1
     the rounding of cdf k would be a visible part of 1 - q, and the accurate
     tail decides alone. *)
  fun nearTie (p, s) q =
    if q <= 0.5 then Real.abs (p - q) <= 1.0E~8 * q
    else
      let val t = 1.0 - q
      in Real.abs (t - s) <= 1.0E~8 * t + (if t > 1.0E~10 then 4.0E~15 else 0.0)
      end
  (* whether cdf k >= q, judged on the smaller tail: near 1 the rounded cdf
     cannot tell, but sf k <= 1 - q can, and 1 - q is exact there *)
  fun reaches (p, s) q = if q <= 0.5 then p >= q else s <= 1.0 - q

  (* The smallest k in [lo, hi] with cdf k >= q, 0 < q < 1, for lo >= 0 and
     tails k = (cdf k, sf k): gallop from the guess with doubling steps, then
     bisect, so the tails are evaluated O(log (distance from the guess))
     times. When even hi falls short the answer is hi if the support ends
     there, and otherwise does not fit an int. *)
  fun discreteQuantile (tails : int -> real * real, cdf : int -> real)
                       (lo, hi, bounded) guess q =
    let
      val start =
        if guess >= real lo
        then (if guess <= real hi then Real.floor guess else hi)
        else lo
      fun reached k = reaches (tails k) q
      fun dbl step = if step >= 536870912 then step else 2 * step
      (* b is reached; the answer is in [a, b] *)
      fun bisect (a, b) =
        if a >= b then b
        else
          let val m = a + (b - a) div 2
          in if reached m then bisect (a, m) else bisect (m + 1, b) end
      (* b is reached *)
      fun down (b, step) =
        if b <= lo then lo
        else
          let val a = if b - lo <= step then lo else b - step
          in if reached a then down (a, dbl step) else bisect (a + 1, b) end
      (* a is not reached *)
      fun up (a, step) =
        if a >= hi then
          (if bounded then hi
           else raise Domain "quantile does not fit a 32-bit int")
        else
          let val b = if hi - a <= step then hi else a + step
          in if reached b then bisect (a + 1, b) else up (b, dbl step) end
      val k = if reached start then down (start, 1) else up (start, 1)
    in
      if k > lo andalso nearTie (tails (k - 1)) q andalso cdf (k - 1) >= q
      then k - 1 else k
    end

  (* The same for a distribution on lo .. hi whose tails are running sums of
     its mass function: up from lo for q <= 1/2, down from hi above, so the
     sum compared is always the small one. *)
  fun scanQuantile (pdf : int -> real, cdf : int -> real) (lo, hi) q =
    let
      fun up (k, acc) =
        if k >= hi then (hi, 1.0)
        else let val acc' = acc + pdf k
             in if acc' >= q then (k, acc) else up (k + 1, acc') end
      val t = 1.0 - q
      (* acc = sf k <= t; the answer is at most k *)
      fun down (k, acc) =
        if k <= lo then (lo, 1.0)
        else let val acc' = acc + pdf k
             in if acc' <= t then down (k - 1, acc') else (k, acc') end
      val (k, other) = if q <= 0.5 then up (lo, 0.0) else down (hi, 0.0)
    in
      if k > lo andalso nearTie (other, other) q andalso cdf (k - 1) >= q
      then k - 1 else k
    end

  (* n successive draws, in order. *)
  fun drawN (draw : rng -> 'a * rng) n s =
    let
      fun go (0, acc, s) = (List.rev acc, s)
        | go (i, acc, s) =
            let val (x, s') = draw s in go (i - 1, x :: acc, s') end
    in
      if n < 0 then raise Domain "the number of draws must be non-negative"
      else go (n, [], s)
    end

  (* Entropy -sum p ln p over the integers of [a, b] (given as reals) from a
     log-pmf that is also defined between the integers. Up to 4000 terms are
     summed. A longer range is summed over its first 1000 terms, where a mass
     function may change fast near the end of its support, and the rest is
     Gauss-Legendre quadrature over panels no wider than `width`, the scale
     on which the pmf varies, or half the distance from 0, with the
     Euler-Maclaurin correction for replacing the sum by an integral. The cost
     is bounded by the number of panels, whatever the variance. *)
  local
    (* nodes and weights of the 8-point rule on [-1, 1], from mpmath *)
    val rule = [ (0.1834346424956498, 0.362683783378362),
                 (0.525532409916329, 0.31370664587788727),
                 (0.7966664774136267, 0.22238103445337448),
                 (0.9602898564975363, 0.10122853629037626) ]
  in
    fun latticeEntropy (logPmf : real -> real) (a, b) width =
      let
        fun f k =
          let val l = logPmf k
          in if l > negInf then ~(Math.exp l * l) else 0.0 end
        fun sum (k, last, acc) =
          if k > last then acc else sum (k + 1.0, last, acc + f k)
        fun panel (l, r) =
          let val h = 0.5 * (r - l)
              val m = l + h
          in h * List.foldl (fn ((x, w), acc) =>
                               acc + w * (f (m - h * x) + f (m + h * x)))
                            0.0 rule end
        fun panels (l, r, acc) =
          if l >= r then acc
          else
            let val m = Real.min (r, l + Real.min (width, 0.5 * l))
            in panels (m, r, acc + panel (l, m)) end
      in
        if b - a <= 4000.0 then sum (a, b, 0.0)
        else
          let val c = a + 1000.0
          in sum (a, c - 1.0, 0.0) + panels (c - 0.5, b + 0.5, 0.0)
             + (f c - f (c - 1.0)) / 24.0 end
      end
  end
  (* The range of integers, as reals, within 40 standard deviations (+10) of
     the mean, cut to [lo, hi]. *)
  fun window (lo, hi) (mean, sd) =
    let val w = 40.0 * sd + 10.0
    in (Real.max (lo, Real.realFloor (mean - w)),
        Real.min (hi, Real.realCeil (mean + w))) end
  (* Entropy of an integer law close to normal, from the log of its variance
     and its skewness: ln (2 pi e var) / 2 - skewness^2 / 12. For the laws
     below the next term is O(1 / var^2), so this is used from var = 1e8 up;
     it also keeps every index `latticeEntropy` meets far below 2^53. *)
  fun nearNormalEntropy (lnVar, skew) =
    0.5 + lnSqrt2Pi + 0.5 * lnVar - skew * skew / 12.0

  (* Pieces of the entropies. digamma x has a pole -1/x at 0; here it is kept
     apart, so that poles of opposite sign cancel exactly in a formula.
     digammaReg x = digamma x + 1/x = digamma (1 + x). *)
  fun digammaReg x = digamma (1.0 + x)
  (* entropy of a unit-scale Gamma a, plus 1/a. For large a from the Stirling
     series, where a + ln Gamma a + (1 - a) digamma a cancels. *)
  fun gammaEntropyReg a =
    if a < 10.0 then
      a + 1.0 + (lnGamma1p a - Math.ln a) + (1.0 - a) * digammaReg a
    else
      let
        val r = 1.0 / (a * a)
        (* ln a - 1/(2a) - digamma a *)
        val t = r * horner digammaCs r
      in 0.5 + lnSqrt2Pi + 0.5 * Math.ln a + 0.5 / a + stirlingTail a
         + (a - 1.0) * t end

  structure Normal =
  struct
    type param = { mu : real, sigma : real }
    fun check { mu, sigma } =
      (checkFinite "mu" mu; checkPos "sigma" sigma)
    fun pdf (par as { mu, sigma }) x =
      let val () = check par
          val z = (x - mu) / sigma
      in Math.exp (~0.5 * z * z) / (sigma * Math.sqrt (2.0 * pi)) end
    fun cdf (par as { mu, sigma }) x =
      (check par; stdNormalCdf ((x - mu) / sigma))
    fun sample (par as { mu, sigma }) s =
      let
        val () = check par
        val (u1, s1) = R.real01 s
        val (u2, s2) = R.real01 s1
        val u1' = if u1 <= 0.0 then 1.0E~300 else u1
        val z = Math.sqrt (~2.0 * Math.ln u1') * Math.cos (2.0 * pi * u2)
      in (mu + sigma * z, s2) end

    (* ---- additions ---- *)
    type rng = rng
    fun logPdf (par as { mu, sigma }) x =
      let val () = check par
          val z = (x - mu) / sigma
      in ~0.5 * z * z - Math.ln sigma - lnSqrt2Pi end
    fun sf (par as { mu, sigma }) x =
      (check par; stdNormalCdf (~((x - mu) / sigma)))
    fun quantile (par as { mu, sigma }) q =
      (check par; checkQ q;
       if Real.== (q, 0.5) then mu else mu + sigma * stdNormalQuantile q)
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { mu, sigma }) = (check par; mu)
    fun variance (par as { mu, sigma }) = (check par; sigma * sigma)
    fun skewness par = (check par; 0.0)
    fun kurtosis par = (check par; 0.0)
    fun entropy (par as { mu, sigma }) =
      (check par; 0.5 + lnSqrt2Pi + Math.ln sigma)
    fun mode (par as { mu, sigma }) = (check par; mu)
    fun support par = (check par; (negInf, posInf))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  structure Gamma =
  struct
    type param = { shape : real, scale : real }
    fun check { shape, scale } =
      (checkPos "shape" shape; checkPos "scale" scale)
    fun pdf (par as { shape, scale }) x =
      if (check par; x <= 0.0 orelse x > Real.maxFinite) then 0.0
      else
        Math.exp ((shape - 1.0) * Math.ln x - x / scale - gammaln shape
                  - shape * Math.ln scale)
    fun cdf (par as { shape, scale }) x =
      (check par; gammaCdf shape scale x)
    (* Marsaglia-Tsang for shape >= 1; for shape < 1 use the standard boost
       g(shape) = g(shape+1) * U^(1/shape) (Marsaglia-Tsang sec. 6) so the
       method stays valid (d = shape - 1/3 would otherwise be negative).
       `logSample` returns the log of a unit-scale draw: for small shapes the
       draw itself underflows to 0. *)
    fun posU u = if u <= 0.0 then 1.0E~300 else u
    fun logSample shape s =
      if shape < 1.0 then
        let
          val (lg, s1) = logSample (shape + 1.0) s
          val (u, s2) = R.real01 s1
        in (lg + Math.ln (posU u) / shape, s2) end
      else
        let val (g, s1) = sampleGe1 shape s in (Math.ln g, s1) end
    and sampleGe1 shape s =
      let
        val d = shape - 1.0 / 3.0
        val c = 1.0 / Math.sqrt (9.0 * d)
        fun draw s =
          let
            val (u1, s1) = R.real01 s
            val (u2, s2) = R.real01 s1
            val z = Math.sqrt (~2.0 * Math.ln (posU u1))
                      * Math.cos (2.0 * pi * u2)
            val v = 1.0 + c * z
          in
            if v <= 0.0 then draw s2
            else
              let
                val v3 = v * v * v
                val (u, s3) = R.real01 s2
              in
                if Math.ln (posU u)
                   < 0.5 * z * z + d - d * v3 + d * Math.ln v3
                then (d * v3, s3)
                else draw s3
              end
          end
      in draw s end
    fun sample (par as { shape, scale }) s =
      let
        val () = check par
      in
        if shape < 1.0 then
          let val (lg, s') = logSample shape s
          in (Math.exp lg * scale, s') end
        else
          let val (g, s') = sampleGe1 shape s in (g * scale, s') end
      end

    (* ---- additions ---- *)
    type rng = rng
    fun logPdf (par as { shape, scale }) x =
      if (check par; x <= 0.0 orelse x > Real.maxFinite) then negInf
      else
        let
          val lnz = Math.ln x - Math.ln scale
          val z = x / scale
        in
          (* through the Poisson term unless x / scale leaves the range *)
          if shape >= 1.0 andalso z > 1.0E~290
          then lnPoissonTerm (shape, z, lnz) + Math.ln (shape / z)
               - Math.ln scale
          else (shape - 1.0) * lnz - z - lnGamma shape - Math.ln scale
        end
    (* (cdf, sf) for x > 0 from the accurate kernel; `cdf` above keeps its
       own *)
    fun tails ({ shape, scale } : param) x =
      let val (p, q, _) = gammaTails (shape, x / scale, Math.ln x - Math.ln scale)
      in (p, q) end
    fun sf par x =
      (check par; if x <= 0.0 then 1.0 else #2 (tails par x))
    (* Solved for u = ln (x / shape) at unit scale, which reaches every real
       x at any scale. The start is the Wilson-Hilferty cube (1931), or the
       leading term of the series, x = (q Gamma (a + 1))^(1/a), where that
       cube is not positive. *)
    fun quantile (par as { shape = a, scale }) q =
      (check par; checkQ q;
       if q <= 0.0 then 0.0
       else if q >= 1.0 then posInf
       else
         let
           val () = checkSearchable "shape" a
           val lna = Math.ln a
           fun tails u = gammaTails (a, scaleExp (a, u), lna + u)
           val w = 1.0 - 1.0 / (9.0 * a)
                   + stdNormalQuantile q / (3.0 * Math.sqrt a)
           val guess =
             if a >= 1.0 andalso w > 0.0 then 3.0 * Math.ln w
             else (Math.ln q + lnGamma1p a) / a - lna
           val u = solveTail tails (tailOf q) (~3000.0, 3000.0) guess
           val x = a * Math.exp u
         in
           if x > 1.0E~300 andalso Real.isFinite x then scale * x
           else Math.exp (u + lna + Math.ln scale)
         end)
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { shape, scale }) = (check par; shape * scale)
    fun variance (par as { shape, scale }) = (check par; shape * scale * scale)
    fun skewness (par as { shape, scale }) = (check par; 2.0 / Math.sqrt shape)
    fun kurtosis (par as { shape, scale }) = (check par; 6.0 / shape)
    fun entropy (par as { shape, scale }) =
      (check par;
       gammaEntropyReg shape - 1.0 / shape + Math.ln scale)
    fun mode (par as { shape, scale }) =
      (check par; if shape >= 1.0 then (shape - 1.0) * scale else 0.0)
    fun support par = (check par; (0.0, posInf))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  structure Beta =
  struct
    type param = { alpha : real, beta : real }
    fun check { alpha, beta } =
      (checkPos "alpha" alpha; checkPos "beta" beta)
    fun pdf (par as { alpha, beta }) x =
      if (check par; x <= 0.0 orelse x >= 1.0) then 0.0
      else Math.exp ((alpha - 1.0) * Math.ln x + (beta - 1.0) * Math.ln (1.0 - x)
                     - gammaln alpha - gammaln beta + gammaln (alpha + beta))
    fun cdf (par as { alpha, beta }) x =
      (check par; betai (alpha, beta, x))
    (* x / (x + y) for Gamma draws x and y, from their logs so that two
       underflowing draws do not give 0/0. *)
    fun sample (par as { alpha, beta }) s =
      let
        val () = check par
        val (lx, s1) = Gamma.logSample alpha s
        val (ly, s2) = Gamma.logSample beta s1
      in (1.0 / (1.0 + Math.exp (ly - lx)), s2) end

    (* ---- additions ---- *)
    type rng = rng
    fun logPdf (par as { alpha, beta }) x =
      if (check par; x <= 0.0 orelse x >= 1.0) then negInf
      else
        let
          val lnx = Math.ln x
          val lny = log1p (~x)
        in
          (* x^a y^b / B (a, b) is the binomial term times a b / (a + b) *)
          lnBinomialTerm (alpha, beta, x, 1.0 - x, lnx, lny)
          + Math.ln (alpha / (alpha + beta)) + Math.ln beta - lnx - lny
        end
    fun sf (par as { alpha, beta }) x =
      (check par;
       if x <= 0.0 then 1.0
       else if x >= 1.0 then 0.0
       else #2 (betaTails (alpha, beta, x, 1.0 - x, Math.ln x, log1p (~x))))
    fun quantile (par as { alpha, beta }) q =
      (check par; checkQ q;
       if q <= 0.0 then 0.0
       else if q >= 1.0 then 1.0
       else
         let
           val () = (checkSearchable "alpha" alpha; checkSearchable "beta" beta)
           val u = betaLogit (alpha, beta, tailOf q)
         in
           if u <= 0.0 then let val e = Math.exp u in e / (1.0 + e) end
           else 1.0 / (1.0 + Math.exp (~u))
         end)
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { alpha, beta }) = (check par; alpha / (alpha + beta))
    fun variance (par as { alpha, beta }) =
      let val () = check par
          val t = alpha + beta
      in alpha / t * (beta / t) / (t + 1.0) end
    (* written so that alpha * beta is never formed: it may leave the range *)
    fun skewness (par as { alpha, beta }) =
      let val () = check par
          val t = alpha + beta
          val e = (beta - alpha) / Math.sqrt alpha / Math.sqrt beta
      in 2.0 * e * (Math.sqrt (t + 1.0) / (t + 2.0)) end
    fun kurtosis (par as { alpha, beta }) =
      let val () = check par
          val t = alpha + beta
          val e = (beta - alpha) / Math.sqrt alpha / Math.sqrt beta
      in 6.0 * (e * ((t + 1.0) / (t + 2.0)) * e - 1.0) / (t + 3.0) end
    (* H (Beta) = h a + h b - h (a + b) - digamma (a + b), h the entropy of a
       unit-scale Gamma; the poles at 0 are collected in the last line. *)
    fun entropy (par as { alpha, beta }) =
      let val () = check par
          val t = alpha + beta
      in gammaEntropyReg alpha + gammaEntropyReg beta - gammaEntropyReg t
         - digammaReg t
         - (alpha / beta + beta / alpha) / t end
    (* Where the density is largest: the interior maximum when both
       parameters exceed 1, an end of [0, 1] when the density is monotone or
       J-shaped, 0.5 for the flat Beta(1, 1), and NaN when both are below 1
       (two modes, one at each end). *)
    fun mode (par as { alpha, beta }) =
      (check par;
       if alpha > 1.0 andalso beta > 1.0
       then (alpha - 1.0) / (alpha + beta - 2.0)
       else if alpha < 1.0 andalso beta < 1.0 then nan
       else if Real.== (alpha, beta) then 0.5
       else if alpha < beta then 0.0
       else 1.0)
    fun support par = (check par; (0.0, 1.0))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  structure Binomial =
  struct
    type param = { n : int, p : real }
    fun choose (n, k) =
      if k < 0 orelse k > n then 0.0
      else
        let val k = Int.min (k, n - k)
            fun loop (i, acc) = if i > k then acc else loop (i + 1, acc * real (n - k + i) / real i)
        in loop (1, 1.0) end
    fun check { n, p } =
      (if n >= 0 then () else raise Domain "n must be non-negative";
       checkProb p)
    (* The direct product is the more accurate form while C(n, k) is small; it
       overflows from n = 1021, so larger n goes through logs. *)
    fun pdf (par as { n, p }) k =
      if (check par; k < 0 orelse k > n) then 0.0
      else if n <= 100 then
        choose (n, k) * Math.pow (p, real k) * Math.pow (1.0 - p, real (n - k))
      else if p <= 0.0 then (if k = 0 then 1.0 else 0.0)
      else if p >= 1.0 then (if k = n then 1.0 else 0.0)
      else
        Math.exp (gammaln (real n + 1.0) - gammaln (real k + 1.0)
                  - gammaln (real (n - k) + 1.0)
                  + real k * Math.ln p + real (n - k) * Math.ln (1.0 - p))
    (* Summed directly for small n, which is the more accurate form there;
       otherwise P(X <= k) = I_{1-p}(n - k, k + 1). *)
    fun cdf (par as { n, p }) k =
      if (check par; k < 0) then 0.0
      else if k >= n then 1.0
      else if n <= 100 then atMost1 (sumTo (pdf par) k)
      else atMost1 (betai (real (n - k), real k + 1.0, 1.0 - p))
    fun sample (par as { n, p }) s =
      let val () = check par
          fun loop (0, acc, s) = (acc, s)
            | loop (i, acc, s) =
                let val (u, s') = R.real01 s in loop (i - 1, if u < p then acc + 1 else acc, s') end
      in loop (n, 0, s) end

    (* ---- additions ---- *)
    type rng = rng
    fun logPdf (par as { n, p }) k =
      if (check par; k < 0 orelse k > n) then negInf
      else if p <= 0.0 then (if k = 0 then 0.0 else negInf)
      else if p >= 1.0 then (if k = n then 0.0 else negInf)
      else lnBinomialTerm (real k, real (n - k), p, 1.0 - p,
                           Math.ln p, log1p (~p))
    (* (cdf, sf) for 0 <= k < n and 0 < p < 1: P(X > k) = I_p(k + 1, n - k) *)
    fun tails ({ n, p } : param) k =
      let val (s, c, _) = betaTails (real k + 1.0, real (n - k), p, 1.0 - p,
                                     Math.ln p, log1p (~p))
      in (c, s) end
    (* summed directly for small n, like cdf *)
    fun sf (par as { n, p }) k =
      if (check par; k < 0) then 1.0
      else if k >= n orelse p <= 0.0 then 0.0
      else if p >= 1.0 then 1.0
      else if n <= 100 then atMost1 (sumFromTo (pdf par) (k + 1, n))
      else #2 (tails par k)
    fun mean (par as { n, p }) = (check par; real n * p)
    fun variance (par as { n, p }) = (check par; real n * p * (1.0 - p))
    fun skewness par =
      let val v = variance par
      in ratio (1.0 - 2.0 * #p par, Math.sqrt v) end
    fun kurtosis (par as { n, p }) =
      let val v = variance par
      in ratio (1.0 - 6.0 * p * (1.0 - p), v) end
    fun quantile (par as { n, p }) q =
      (check par; checkQ q;
       if p <= 0.0 then 0
       else if p >= 1.0 then n
       else if q <= 0.0 then 0
       else if q >= 1.0 then n
       else if n > intCap then raise Domain "n must be below 2^31 for quantile"
       else
         discreteQuantile
           (fn k => if k >= n then (1.0, 0.0) else tails par k, cdf par)
           (0, n, true)
           (mean par + stdNormalQuantile q * Math.sqrt (variance par)) q)
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun entropy (par as { n, p }) =
      let
        val v = variance par
        val rn = real n
        (* n - X has the same entropy; 1 - p is exact for p > 1/2 *)
        val p = if p > 0.5 then 1.0 - p else p
        val lnp = Math.ln p
        val lnq = log1p (~p)
        fun logPmf k =
          if k > rn then negInf
          else lnBinomialTerm (k, rn - k, p, 1.0 - p, lnp, lnq)
      in
        if p <= 0.0 then 0.0
        else if v >= 1.0E8 then nearNormalEntropy (Math.ln v, skewness par)
        else latticeEntropy logPmf
               (window (0.0, rn) (rn * p, Math.sqrt v)) (Math.sqrt v)
      end
    fun mode (par as { n, p }) =
      let val () = check par
          val m = Real.realFloor ((real n + 1.0) * p)
      in if m >= real n then n else Real.floor m end
    fun support (par as { n, p }) =
      (check par;
       (if p >= 1.0 then n else 0, SOME (if p <= 0.0 then 0 else n)))

    (* One uniform: walk the pmf up from 0 (p <= 1/2, n p < 10). The walk
       also stops once the running sum no longer grows, so that a uniform
       above the rounded total cannot send it all the way to n. *)
    fun sampleInversion (n, p) s =
      let
        val (u, s') = R.real01 s
        val r = p / (1.0 - p)
        val np = real n * p
        fun go (k, f, acc) =
          let val acc' = acc + f
          in
            if u < acc' orelse k >= n
               orelse (Real.== (acc', acc) andalso real k > np)
            then k
            else go (k + 1, f * r * real (n - k) / real (k + 1), acc')
          end
      in (go (0, Math.exp (real n * log1p (~p)), 0.0), s') end
    (* Hormann, "The generation of binomial random variates", J. Statist.
       Comput. Simul. 46 (1993), algorithm BTRS (transformed rejection with
       squeeze), for p <= 1/2 and n p >= 10. The acceptance test compares with
       the log of pmf k / pmf m, m the mode, written with log-gammas. *)
    fun sampleBtrs (n, p) s =
      let
        val rn = real n
        val spq = Math.sqrt (rn * p * (1.0 - p))
        val b = 1.15 + 2.53 * spq
        val a = ~0.0873 + 0.0248 * b + 0.01 * p
        val c = rn * p + 0.5
        val vr = 0.92 - 4.2 / b
        val alpha = (2.83 + 5.1 / b) * spq
        val lnr = Math.ln (p / (1.0 - p))
        val m = Real.realFloor ((rn + 1.0) * p)
        val hm = gammaln (m + 1.0) + gammaln (rn - m + 1.0)
        fun loop s =
          let
            val (u1, s1) = R.real01 s
            val (v, s2) = R.real01 s1
            val u = u1 - 0.5
            val us = 0.5 - Real.abs u
          in
            if us <= 0.0 then loop s2
            else
              let
                val k = Real.realFloor ((2.0 * a / us + b) * u + c)
                fun accept () =
                  Math.ln (if v <= 0.0 then 1.0E~300 else v)
                    + Math.ln (alpha / (a / (us * us) + b))
                  <= hm - gammaln (k + 1.0) - gammaln (rn - k + 1.0)
                     + (k - m) * lnr
              in
                if k < 0.0 orelse k > rn then loop s2
                else if (us >= 0.07 andalso v <= vr) orelse accept ()
                then (Real.floor k, s2)
                else loop s2
              end
          end
      in loop s end
    (* The same law as `sample` from a different stream: `sample` spends n
       uniforms per draw, this spends one (inversion) when n min (p, 1 - p)
       is below 10 and otherwise two per attempt (BTRS). *)
    fun sampleFast (par as { n, p }) s =
      let
        val () = check par
        val flip = p > 0.5
        val pp = if flip then 1.0 - p else p
        val (k, s') =
          if real n * pp < 10.0 then sampleInversion (n, pp) s
          else sampleBtrs (n, pp) s
      in (if flip then n - k else k, s') end
    fun sampleFastN par n s = (check par; drawN (sampleFast par) n s)
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  structure Poisson =
  struct
    type param = { lambda : real }
    fun check { lambda } = checkNonNeg "lambda" lambda
    fun pdf (par as { lambda }) k =
      if (check par; k < 0) then 0.0
      else if lambda <= 0.0 then (if k = 0 then 1.0 else 0.0)
      else Math.exp (~lambda + real k * Math.ln lambda - gammaln (real k + 1.0))
    fun cdf (par as { lambda }) k =
      if (check par; k < 0) then 0.0
      else if lambda <= 100.0 andalso k <= 1000
      then atMost1 (sumTo (pdf par) k)
      else #2 (gammaincPQ (real k + 1.0, lambda))
    (* Knuth's product of uniforms; needs exp (~lambda) well above underflow. *)
    fun sampleProduct lambda s =
      let
        val lcap = Math.exp (~lambda)
        fun loop (k, p, s) =
          let val (u, s') = R.real01 s val p' = p * u
          in if p' <= lcap then (k, s') else loop (k + 1, p', s') end
      in loop (0, 1.0, s) end
    (* Hormann's transformed rejection PTRS (1993), valid for lambda >= 10. *)
    fun samplePtrs lambda s =
      let
        val lnLambda = Math.ln lambda
        val b = 0.931 + 2.53 * Math.sqrt lambda
        val a = ~0.059 + 0.02483 * b
        val lnInvAlpha = Math.ln (1.1239 + 1.1328 / (b - 3.4))
        val vr = 0.9277 - 3.6224 / (b - 2.0)
        fun loop s =
          let
            val (u1, s1) = R.real01 s
            val (v, s2) = R.real01 s1
            val u = u1 - 0.5
            val us = 0.5 - Real.abs u
          in
            if us <= 0.0 orelse (us < 0.013 andalso v > us) then loop s2
            else
              let
                val k = Real.realFloor ((2.0 * a / us + b) * u + lambda + 0.43)
                fun accept () =
                  Math.ln (if v <= 0.0 then 1.0E~300 else v) + lnInvAlpha
                    - Math.ln (a / (us * us) + b)
                  <= k * lnLambda - lambda - gammaln (k + 1.0)
              in
                if k < 0.0 then loop s2
                else if (us >= 0.07 andalso v <= vr) orelse accept ()
                then (Real.floor k, s2)
                else loop s2
              end
          end
      in loop s end
    (* The bound leaves thousands of standard deviations below 2^31, so a draw
       fits an int on every compiler. *)
    fun sample (par as { lambda }) s =
      (check par;
       if lambda > 2.0E9
       then raise Domain "lambda must be at most 2e9 to sample" else ();
       if lambda < 500.0 then sampleProduct lambda s else samplePtrs lambda s)

    (* ---- additions ---- *)
    type rng = rng
    fun logPdf (par as { lambda }) k =
      if (check par; k < 0) then negInf
      else if lambda <= 0.0 then (if k = 0 then 0.0 else negInf)
      else lnPoissonTerm (real k, lambda, Math.ln lambda)
    (* (cdf, sf) for k >= 0 and lambda > 0: P(X > k) = P(k + 1, lambda), the
       lower regularised incomplete gamma *)
    fun tails ({ lambda } : param) k =
      let val (s, c, _) = gammaTails (real k + 1.0, lambda, Math.ln lambda)
      in (c, s) end
    fun sf (par as { lambda }) k =
      if (check par; k < 0) then 1.0
      else if lambda <= 0.0 then 0.0
      else #2 (tails par k)
    fun quantile (par as { lambda }) q =
      (check par; checkQ q;
       if q <= 0.0 orelse lambda <= 0.0 then 0
       else if q >= 1.0
       then raise Domain "quantile 1 of an unbounded distribution"
       else
         (checkSearchable "lambda" lambda;
          discreteQuantile (tails par, cdf par) (0, intCap, false)
            (lambda + stdNormalQuantile q * Math.sqrt lambda) q))
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { lambda }) = (check par; lambda)
    fun variance (par as { lambda }) = (check par; lambda)
    fun skewness (par as { lambda }) =
      (check par; ratio (1.0, Math.sqrt lambda))
    fun kurtosis (par as { lambda }) = (check par; ratio (1.0, lambda))
    (* Summed up to lambda = 1000; beyond that the asymptotic series
       0.5 ln (2 pi e lambda) - 1/(12 lambda) - 1/(24 lambda^2)
       - 19/(360 lambda^3), whose next term is O(lambda^-4). *)
    fun entropy (par as { lambda }) =
      (check par;
       if lambda <= 0.0 then 0.0
       else if lambda <= 1000.0
       then latticeEntropy
              (fn k => lnPoissonTerm (k, lambda, Math.ln lambda))
              (window (0.0, posInf) (lambda, Math.sqrt lambda)) (Math.sqrt lambda)
       else
         let val r = 1.0 / lambda
         in 0.5 * Math.ln (2.0 * pi * Math.exp 1.0 * lambda)
            - r * (1.0 / 12.0 + r * (1.0 / 24.0 + r * 19.0 / 360.0)) end)
    fun mode (par as { lambda }) =
      (check par;
       if lambda > real intCap
       then raise Domain "mode does not fit a 32-bit int"
       else Real.floor lambda)
    fun support (par as { lambda }) =
      (check par; (0, if lambda <= 0.0 then SOME 0 else NONE))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  (* ================= further continuous distributions ================= *)

  structure Uniform =
  struct
    type rng = rng
    type param = { lo : real, hi : real }
    fun check { lo, hi } =
      (checkFinite "lo" lo; checkFinite "hi" hi;
       if lo < hi andalso Real.isFinite (hi - lo) then ()
       else raise Domain "lo must be below hi, and hi - lo finite")
    fun pdf (par as { lo, hi }) x =
      (check par;
       if Real.isNan x then x
       else if x >= lo andalso x <= hi then 1.0 / (hi - lo) else 0.0)
    fun logPdf (par as { lo, hi }) x =
      (check par;
       if Real.isNan x then x
       else if x >= lo andalso x <= hi then 0.0 - Math.ln (hi - lo)
       else negInf)
    fun cdf (par as { lo, hi }) x =
      (check par;
       if x <= lo then 0.0 else if x >= hi then 1.0
       else (x - lo) / (hi - lo))
    fun sf (par as { lo, hi }) x =
      (check par;
       if x <= lo then 1.0 else if x >= hi then 0.0
       else (hi - x) / (hi - lo))
    fun quantile (par as { lo, hi }) q =
      (check par; checkQ q;
       if q >= 1.0 then hi else lo + q * (hi - lo))
    fun sample (par as { lo, hi }) s =
      let val () = check par
          val (u, s') = R.real01 s
      in (lo + u * (hi - lo), s') end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { lo, hi }) = (check par; lo + 0.5 * (hi - lo))
    fun variance (par as { lo, hi }) =
      (check par; (hi - lo) * (hi - lo) / 12.0)
    fun skewness par = (check par; 0.0)
    fun kurtosis par = (check par; ~1.2)
    fun entropy (par as { lo, hi }) = (check par; Math.ln (hi - lo))
    (* every point is a mode; the midpoint is reported *)
    val mode = mean
    fun support (par as { lo, hi }) = (check par; (lo, hi))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  structure Exponential =
  struct
    type rng = rng
    type param = { rate : real }
    fun check { rate } = checkPos "rate" rate
    fun pdf (par as { rate }) x =
      (check par; if x < 0.0 then 0.0 else rate * Math.exp (~rate * x))
    fun logPdf (par as { rate }) x =
      (check par; if x < 0.0 then negInf else Math.ln rate - rate * x)
    fun cdf (par as { rate }) x =
      (check par; if x <= 0.0 then 0.0 else ~(expm1 (~rate * x)))
    fun sf (par as { rate }) x =
      (check par; if x <= 0.0 then 1.0 else Math.exp (~rate * x))
    fun quantile (par as { rate }) q =
      (check par; checkQ q;
       if q <= 0.0 then 0.0 else ~(log1p (~q)) / rate)
    (* inversion of one uniform u in [0, 1): -ln (1 - u) / rate *)
    fun sample (par as { rate }) s =
      let val () = check par
          val (u, s') = R.real01 s
      in (if u <= 0.0 then 0.0 else ~(log1p (~u)) / rate, s') end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { rate }) = (check par; 1.0 / rate)
    fun variance (par as { rate }) = (check par; 1.0 / rate / rate)
    fun skewness par = (check par; 2.0)
    fun kurtosis par = (check par; 6.0)
    fun entropy (par as { rate }) = (check par; 1.0 - Math.ln rate)
    fun mode par = (check par; 0.0)
    fun support par = (check par; (0.0, posInf))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  structure LogNormal =
  struct
    type rng = rng
    type param = { mu : real, sigma : real }
    fun check { mu, sigma } = (checkFinite "mu" mu; checkPos "sigma" sigma)
    fun logPdf (par as { mu, sigma }) x =
      if (check par; x <= 0.0 orelse x > Real.maxFinite) then negInf
      else
        let val lx = Math.ln x
            val z = (lx - mu) / sigma
        in ~0.5 * z * z - lx - Math.ln sigma - lnSqrt2Pi end
    fun pdf par x =
      let val l = logPdf par x in if l > negInf then Math.exp l
                                  else if Real.isNan l then l else 0.0 end
    fun cdf (par as { mu, sigma }) x =
      (check par;
       if x <= 0.0 then 0.0 else stdNormalCdf ((Math.ln x - mu) / sigma))
    fun sf (par as { mu, sigma }) x =
      (check par;
       if x <= 0.0 then 1.0 else stdNormalCdf (~((Math.ln x - mu) / sigma)))
    fun quantile (par as { mu, sigma }) q =
      (check par; checkQ q;
       if q <= 0.0 then 0.0
       else if q >= 1.0 then posInf
       else Math.exp (mu + sigma * stdNormalQuantile q))
    fun sample (par as { mu, sigma }) s =
      let val (z, s') = Normal.sample { mu = mu, sigma = sigma } s
      in (Math.exp z, s') end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { mu, sigma }) =
      (check par; Math.exp (mu + 0.5 * sigma * sigma))
    fun variance (par as { mu, sigma }) =
      let val () = check par
          val s2 = sigma * sigma
      in
        (* (e^s2 - 1) e^(2 mu + s2); for large s2 with e^s2 taken out of the
           bracket, so that no infinite factor meets a zero one *)
        if s2 <= 1.0 then
          let val e = Math.exp (2.0 * mu + s2)
          in
            if s2 > 1.0E~300 andalso Real.isFinite e then expm1 s2 * e
            else
              Math.exp (2.0 * mu + s2
                        + (if s2 > 1.0E~300 then Math.ln (expm1 s2)
                           else 2.0 * Math.ln sigma))
          end
        else ~(expm1 (~s2)) * Math.exp (2.0 * (mu + s2))
      end
    fun skewness (par as { mu, sigma }) =
      let val () = check par
          val s2 = sigma * sigma
      in (Math.exp s2 + 2.0) * Math.sqrt (expm1 s2) end
    (* e^4s + 2 e^3s + 3 e^2s - 6, s = sigma^2, each term less its limit *)
    fun kurtosis (par as { mu, sigma }) =
      let val () = check par
          val s2 = sigma * sigma
      in expm1 (4.0 * s2) + 2.0 * expm1 (3.0 * s2) + 3.0 * expm1 (2.0 * s2) end
    fun entropy (par as { mu, sigma }) =
      (check par; mu + 0.5 + lnSqrt2Pi + Math.ln sigma)
    fun mode (par as { mu, sigma }) =
      (check par; Math.exp (mu - sigma * sigma))
    fun support par = (check par; (0.0, posInf))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  (* Chi-square with df degrees of freedom is Gamma (df / 2, scale 2). *)
  structure ChiSquare =
  struct
    type rng = rng
    type param = { df : real }
    fun g { df } : Gamma.param =
      (checkPos "df" df; { shape = 0.5 * df, scale = 2.0 })
    fun logPdf par = Gamma.logPdf (g par)
    fun pdf par x = Math.exp (logPdf par x)
    fun cdf par x =
      let val gp = g par
      in if x <= 0.0 then 0.0 else #1 (Gamma.tails gp x) end
    fun sf par = Gamma.sf (g par)
    fun quantile par = Gamma.quantile (g par)
    fun sample par = Gamma.sample (g par)
    fun sampleN par = Gamma.sampleN (g par)
    fun mean par = Gamma.mean (g par)
    fun variance par = Gamma.variance (g par)
    fun skewness par = Gamma.skewness (g par)
    fun kurtosis par = Gamma.kurtosis (g par)
    fun entropy par = Gamma.entropy (g par)
    fun mode par = Gamma.mode (g par)
    fun support par = Gamma.support (g par)
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  structure StudentT =
  struct
    type rng = rng
    type param = { df : real }
    fun check { df } = checkPos "df" df
    (* ln (Gamma ((v+1)/2) / (Gamma (v/2) sqrt (v pi))) *)
    fun lnNorm v =
      lnGammaRatio (0.5 * v, 0.5) - 0.5 * (Math.ln v + Math.ln pi)
    (* x^2 / df and its log, which is right where the square is not *)
    fun odds (df, x) =
      (x / df * x, 2.0 * Math.ln (Real.abs x) - Math.ln df)
    fun logPdf (par as { df }) x =
      let
        val () = check par
        val (w, lnw) = odds (df, x)
        val l = if w > 1.0E300 then lnw else log1p w
      in lnNorm df - (0.5 * df + 0.5) * l end
    fun pdf par x = Math.exp (logPdf par x)
    (* (P(0 < T < t), P(T > t)) for t >= 0: with w = t^2 / df, twice these are
       I_y(1/2, df/2) and I_(1-y)(df/2, 1/2) at y = w / (1 + w). *)
    fun halves (v, t) =
      if t <= 0.0 then (0.0, 0.5)
      else
        let val (w, lnw) = odds (v, t)
            val (c, u, _) = betaTailsOdds (0.5, 0.5 * v, w, lnw)
        in (0.5 * c, 0.5 * u) end
    fun cdf (par as { df }) x =
      (check par;
       if x > 0.0 then 0.5 + #1 (halves (df, x)) else #2 (halves (df, ~x)))
    fun sf (par as { df }) x =
      (check par;
       if x < 0.0 then 0.5 + #1 (halves (df, ~x)) else #2 (halves (df, x)))
    (* By symmetry only the upper half is searched, for the tail
       min (q, 1 - q), or, near the middle, for the central part q - 1/2,
       which is exact there. *)
    fun quantile (par as { df }) q =
      (check par; checkQ q;
       if q <= 0.0 then negInf
       else if q >= 1.0 then posInf
       else if Real.== (q, 0.5) then 0.0
       else
         let
           val () = checkSearchable "df" (0.5 * df)
           val t = if q < 0.5 then q else 1.0 - q
           val want = if t > 0.25 then Lower (2.0 * Real.abs (q - 0.5))
                      else Upper (2.0 * t)
           val u = 0.5 * betaLogit (0.5, 0.5 * df, want)
           val x = scaleExp (Math.sqrt df, u)
         in if q < 0.5 then ~x else x end)
    (* Z / sqrt (G / (df / 2)) for a standard normal Z and a unit-scale
       Gamma (df / 2) draw G, taken in logs so a small df cannot divide by an
       underflowed G. *)
    fun sample (par as { df }) s =
      let
        val () = check par
        val (z, s1) = Normal.sample { mu = 0.0, sigma = 1.0 } s
        val (lg, s2) = Gamma.logSample (0.5 * df) s1
      in (z * Math.exp (0.5 * (Math.ln (0.5 * df) - lg)), s2) end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    (* Moments that do not exist are NaN; an infinite variance or kurtosis is
       reported as +inf. *)
    fun mean (par as { df }) = (check par; if df > 1.0 then 0.0 else nan)
    fun variance (par as { df }) =
      (check par;
       if df > 2.0 then df / (df - 2.0)
       else if df > 1.0 then posInf else nan)
    fun skewness (par as { df }) = (check par; if df > 3.0 then 0.0 else nan)
    fun kurtosis (par as { df }) =
      (check par;
       if df > 4.0 then 6.0 / (df - 4.0)
       else if df > 2.0 then posInf else nan)
    fun entropy (par as { df }) =
      (check par;
       let
         val a = 0.5 * df
         (* digamma (a + 1/2) - digamma a, the recurrence steps taken
            together so that large terms do not cancel *)
         fun shift (a, acc) =
           if a < 10.0
           then shift (a + 1.0, acc + 0.5 / a / (a + 0.5)) else (a, acc)
         val (b, acc) = shift (a, 0.0)
         fun tail x = let val r = 1.0 / (x * x) in r * horner digammaCs r end
         val c = b + 0.5
         val diff = acc + log1p (0.5 / b) + 0.25 / b / c + (tail b - tail c)
       in (a + 0.5) * diff - lnNorm df end)
    fun mode par = (check par; 0.0)
    fun support par = (check par; (negInf, posInf))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  structure FDist =
  struct
    type rng = rng
    type param = { d1 : real, d2 : real }
    fun check { d1, d2 } = (checkPos "d1" d1; checkPos "d2" d2)
    (* w = d1 x / d2 and its log, which is right where w is 0 or infinite *)
    fun odds ({ d1, d2 } : param, x) =
      (d1 / d2 * x, Math.ln d1 - Math.ln d2 + Math.ln x)
    (* x pdf x = y^a (1-y)^b / B (a, b) at y = w / (1 + w), a = d1/2, b = d2/2 *)
    fun logPdf (par as { d1, d2 }) x =
      if (check par; x <= 0.0 orelse x > Real.maxFinite) then negInf
      else
        let
          val (w, lnw) = odds (par, x)
          val a = 0.5 * d1
          val b = 0.5 * d2
          fun term (y, yc, lny, lnyc) = lnBinomialTerm (a, b, y, yc, lny, lnyc)
          val t =
            if Real.isNan w then w
            else if w <= 1.0 then
              let val l = log1p w
              in term (w / (1.0 + w), 1.0 / (1.0 + w), lnw - l, ~l) end
            else
              let val v = if w > Real.maxFinite then 0.0 else 1.0 / w
                  val l = log1p v
              in term (1.0 / (1.0 + v), v / (1.0 + v), ~l, ~lnw - l) end
        in t + Math.ln (a / (a + b)) + Math.ln b - Math.ln x end
    fun pdf par x = Math.exp (logPdf par x)
    fun tails (par as { d1, d2 } : param) x =
      let val (w, lnw) = odds (par, x)
      in betaTailsOdds (0.5 * d1, 0.5 * d2, w, lnw) end
    fun cdf par x = (check par; if x <= 0.0 then 0.0 else #1 (tails par x))
    fun sf par x = (check par; if x <= 0.0 then 1.0 else #2 (tails par x))
    (* solved for ln w, so that neither y nor 1 - y is ever formed *)
    fun quantile (par as { d1, d2 }) q =
      (check par; checkQ q;
       if q <= 0.0 then 0.0
       else if q >= 1.0 then posInf
       else
         let
           val () = (checkSearchable "d1" (0.5 * d1);
                     checkSearchable "d2" (0.5 * d2))
           val u = betaLogit (0.5 * d1, 0.5 * d2, tailOf q)
           val r = d2 / d1
         in
           if r > 0.0 andalso Real.isFinite r then scaleExp (r, u)
           else Math.exp (u + Math.ln d2 - Math.ln d1)
         end)
    (* (G1 / d1) / (G2 / d2) for unit-scale Gamma (d1/2) and Gamma (d2/2)
       draws, from their logs. *)
    fun sample (par as { d1, d2 }) s =
      let
        val () = check par
        val (l1, s1) = Gamma.logSample (0.5 * d1) s
        val (l2, s2) = Gamma.logSample (0.5 * d2) s1
      in (Math.exp (l1 - l2) * (d2 / d1), s2) end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    (* A moment that is infinite is +inf; one that does not exist is NaN. *)
    fun mean (par as { d1, d2 }) =
      (check par; if d2 > 2.0 then d2 / (d2 - 2.0) else posInf)
    fun variance (par as { d1, d2 }) =
      (check par;
       if d2 > 4.0 then
         let val r = d2 / (d2 - 2.0)
         in 2.0 * r * r * (1.0 / (d2 - 4.0) + (d2 - 2.0) / (d2 - 4.0) / d1) end
       else if d2 > 2.0 then posInf else nan)
    (* (2 d1 + d2 - 2) sqrt (8 (d2 - 4))
       / ((d2 - 6) sqrt (d1 (d1 + d2 - 2))), without forming the products.
       The third moment is infinite up to d2 = 6; while the variance is
       finite (d2 > 4) so is the scale, and the skewness is +inf. *)
    fun skewness (par as { d1, d2 }) =
      (check par;
       if d2 > 6.0 then
         let val r = Math.sqrt ((d1 + (d2 - 2.0)) / d1)
         in (r + 1.0 / r) * (Math.sqrt (8.0 * (d2 - 4.0)) / (d2 - 6.0)) end
       else if d2 > 4.0 then posInf else nan)
    fun kurtosis (par as { d1, d2 }) =
      (check par;
       if d2 > 8.0 then
         let
           val m = d2 - 2.0
           val g = (5.0 * d2 - 22.0) / (d2 - 6.0) / (d2 - 8.0)
           val h = (d2 - 4.0) / (d2 - 6.0) * (m / (d2 - 8.0))
         in 12.0 * (g + h * (m / (d1 + m)) / d1) end
       else if d2 > 4.0 then posInf else nan)
    (* h a + h b - h (a + b) - 2 digamma b + digamma (a + b) + ln (d2 / d1),
       h as for Beta; the poles at 0 add up to 1/b - 1/a *)
    fun entropy (par as { d1, d2 }) =
      let val () = check par
          val a = 0.5 * d1
          val b = 0.5 * d2
          val t = a + b
          val reg = gammaEntropyReg a + gammaEntropyReg b - gammaEntropyReg t
      in reg - 2.0 * digammaReg b + digammaReg t
         + (Math.ln d2 - Math.ln d1) + (a - b) / a / b end
    fun mode (par as { d1, d2 }) =
      (check par;
       if d1 > 2.0 then (d1 - 2.0) / d1 * (d2 / (d2 + 2.0)) else 0.0)
    fun support par = (check par; (0.0, posInf))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  (* ================= further discrete distributions ================= *)

  structure Bernoulli =
  struct
    type rng = rng
    type param = { p : real }
    fun check { p } = checkProb p
    fun pdf (par as { p }) k =
      (check par; if k = 0 then 1.0 - p else if k = 1 then p else 0.0)
    fun logPdf (par as { p }) k =
      (check par;
       if k = 0 then (if p <= 0.0 then 0.0 else log1p (~p))
       else if k = 1 then Math.ln p else negInf)
    fun cdf (par as { p }) k =
      (check par; if k < 0 then 0.0 else if k = 0 then 1.0 - p else 1.0)
    fun sf (par as { p }) k =
      (check par; if k < 0 then 1.0 else if k = 0 then p else 0.0)
    fun quantile (par as { p }) q =
      (check par; checkQ q;
       if p >= 1.0 then 1
       else if p <= 0.0 orelse q <= 0.0 then 0
       else if (if q <= 0.5 then q <= 1.0 - p else p <= 1.0 - q) then 0
       else 1)
    fun sample (par as { p }) s =
      let val () = check par
          val (u, s') = R.real01 s
      in (if u < p then 1 else 0, s') end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { p }) = (check par; p)
    fun variance (par as { p }) = (check par; p * (1.0 - p))
    fun skewness (par as { p }) =
      ratio (1.0 - 2.0 * p, Math.sqrt (variance par))
    fun kurtosis (par as { p }) =
      ratio (1.0 - 6.0 * p * (1.0 - p), variance par)
    fun entropy (par as { p }) =
      (check par;
       if p <= 0.0 orelse p >= 1.0 then 0.0
       else ~(p * Math.ln p) - (1.0 - p) * log1p (~p))
    fun mode (par as { p }) = (check par; if p > 0.5 then 1 else 0)
    fun support (par as { p }) =
      (check par; (if p >= 1.0 then 1 else 0, SOME (if p <= 0.0 then 0 else 1)))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  (* The number of failures before the first success: P(X = k) = p (1-p)^k. *)
  structure Geometric =
  struct
    type rng = rng
    type param = { p : real }
    fun check { p } =
      if p > 0.0 andalso p <= 1.0 then ()
      else raise Domain "p must be in (0,1]"
    fun logPdf (par as { p }) k =
      if (check par; k < 0) then negInf
      else if p >= 1.0 then (if k = 0 then 0.0 else negInf)
      else Math.ln p + real k * log1p (~p)
    fun pdf par k =
      let val l = logPdf par k in if l > negInf then Math.exp l else 0.0 end
    fun cdf (par as { p }) k =
      if (check par; k < 0) then 0.0
      else if p >= 1.0 then 1.0
      else ~(expm1 ((real k + 1.0) * log1p (~p)))
    fun sf (par as { p }) k =
      if (check par; k < 0) then 1.0
      else if p >= 1.0 then 0.0
      else Math.exp ((real k + 1.0) * log1p (~p))
    (* The closed form ceil (ln (1 - q) / ln (1 - p)) - 1, then moved by the
       few steps rounding may have cost so that the definition holds against
       `cdf`, or against `sf` where that is the smaller. *)
    fun quantile (par as { p }) q =
      (check par; checkQ q;
       if q <= 0.0 orelse p >= 1.0 then 0
       else if q >= 1.0
       then raise Domain "quantile 1 of an unbounded distribution"
       else
         let
           val r = Real.realCeil (log1p (~q) / log1p (~p) - 1.0)
           val () = if r < real intCap then ()
                    else raise Domain "quantile does not fit a 32-bit int"
           val k0 = if r > 0.0 then Real.floor r else 0
           fun reached k = reaches (cdf par k, sf par k) q
           fun down (k, fuel) =
             if fuel > 0 andalso k > 0 andalso reached (k - 1)
             then down (k - 1, fuel - 1) else k
           fun up (k, fuel) =
             if fuel > 0 andalso k < intCap andalso not (reached k)
             then up (k + 1, fuel - 1) else k
           val k = down (up (k0, 8), 8)
         in
           if k > 0 andalso nearTie (cdf par (k - 1), sf par (k - 1)) q
              andalso cdf par (k - 1) >= q
           then k - 1 else k
         end)
    (* Inversion of one uniform: floor (ln (1 - u) / ln (1 - p)). The largest
       value a 53-bit uniform can give is 36.8 / p, which is why p below 2e-8
       is refused: the draw might not fit a 32-bit int. *)
    fun sample (par as { p }) s =
      let
        val () = check par
        val () = if p >= 2.0E~8 then ()
                 else raise Domain "p must be at least 2e-8 to sample"
        val (u, s') = R.real01 s
      in
        (if u <= 0.0 orelse p >= 1.0 then 0
         else Real.floor (log1p (~u) / log1p (~p)), s')
      end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { p }) = (check par; (1.0 - p) / p)
    fun variance (par as { p }) = (check par; (1.0 - p) / p / p)
    fun skewness (par as { p }) =
      (check par; ratio (2.0 - p, Math.sqrt (1.0 - p)))
    fun kurtosis (par as { p }) =
      (check par; if p < 1.0 then 6.0 + p * p / (1.0 - p) else nan)
    fun entropy (par as { p }) =
      (check par;
       if p >= 1.0 then 0.0
       else ~(Math.ln p) - (1.0 - p) * (log1p (~p) / p))
    fun mode par = (check par; 0)
    fun support (par as { p }) =
      (check par; (0, if p >= 1.0 then SOME 0 else NONE))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  (* The number of failures before the r-th success, r > 0 real:
     P(X = k) = Gamma(k + r) / (k! Gamma(r)) p^r (1-p)^k. *)
  structure NegBinomial =
  struct
    type rng = rng
    type param = { r : real, p : real }
    fun check { r, p } =
      (checkPos "r" r;
       if p > 0.0 andalso p <= 1.0 then ()
       else raise Domain "p must be in (0,1]")
    (* for real k >= 0 and p < 1: r / (r + k) times the probability of r
       successes and k failures in r + k trials *)
    fun logPmf ({ r, p } : param) k =
      lnBinomialTerm (r, k, p, 1.0 - p, Math.ln p, log1p (~p))
      - log1p (k / r)
    fun logPdf (par as { r, p }) k =
      if (check par; k < 0) then negInf
      else if p >= 1.0 then (if k = 0 then 0.0 else negInf)
      else logPmf par (real k)
    fun pdf par k =
      let val l = logPdf par k in if l > negInf then Math.exp l else 0.0 end
    (* (cdf, sf) for k >= 0 and p < 1: P(X <= k) = I_p(r, k + 1) and
       P(X > k) = I_(1-p)(k + 1, r) *)
    fun tails ({ r, p } : param) k =
      let val (c, s, _) = betaTails (r, real k + 1.0, p, 1.0 - p,
                                     Math.ln p, log1p (~p))
      in (c, s) end
    fun cdf (par as { r, p }) k =
      if (check par; k < 0) then 0.0
      else if p >= 1.0 then 1.0
      else #1 (tails par k)
    fun sf (par as { r, p }) k =
      if (check par; k < 0) then 1.0
      else if p >= 1.0 then 0.0
      else #2 (tails par k)
    fun mean (par as { r, p }) = (check par; r * (1.0 - p) / p)
    fun variance (par as { r, p }) = (check par; r * (1.0 - p) / p / p)
    fun skewness (par as { r, p }) =
      (check par; ratio (2.0 - p, Math.sqrt (r * (1.0 - p))))
    fun kurtosis (par as { r, p }) =
      (check par;
       if p < 1.0 then 6.0 / r + p * p / (r * (1.0 - p)) else nan)
    fun quantile (par as { r, p }) q =
      (check par; checkQ q;
       if q <= 0.0 orelse p >= 1.0 then 0
       else if q >= 1.0
       then raise Domain "quantile 1 of an unbounded distribution"
       else
         (checkSearchable "r" r;
          discreteQuantile (tails par, cdf par) (0, intCap, false)
            (mean par + stdNormalQuantile q * Math.sqrt (variance par)) q))
    (* A Poisson draw whose mean is a Gamma (r, (1-p)/p) draw. Raises Domain
       when that mean is above 2e9, as Poisson.sample does. *)
    fun sample (par as { r, p }) s =
      if (check par; p >= 1.0) then (0, s)
      else
        let val (g, s1) = Gamma.sample { shape = r, scale = (1.0 - p) / p } s
        in Poisson.sample { lambda = g } s1 end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    (* The law tends to a Gamma (r, 1/p), not to a normal, as p -> 0, so the
       upper end of the range is set by the decay rate -ln (1 - p) of the
       tail as well as by the standard deviation: what is left out is below
       e^-45 of the rest. The Gamma limit, with the first correction in p,
       is used for p < 1e-16 and r >= 1, and for p < 1e-7 and r >= 1600, where
       what it leaves out is O(p^2) and where the range would start above
       2^53, beyond which the integers cannot be stepped through. *)
    fun entropy (par as { r, p }) =
      (check par;
       if p >= 1.0 then 0.0
       else if r * (1.0 - p) >= 1.0E8 then
         nearNormalEntropy (Math.ln r + log1p (~p) - 2.0 * Math.ln p,
                            (2.0 - p) / Math.sqrt (r * (1.0 - p)))
       else if r >= 1.0 andalso p < 1.0E~16
               orelse r >= 1600.0 andalso p < 1.0E~7 then
         gammaEntropyReg r - 1.0 / r - Math.ln p + 0.5 * log1p (~p)
       else if p < 1.0E~300 then
         raise Domain "p must be at least 1e-300 for entropy when r < 1"
       else
         let
           val sd = Math.sqrt (r * (1.0 - p)) / p
           val (a, b) = window (0.0, posInf) (mean par, sd)
           val b = Real.realCeil (b + 45.0 / ~(log1p (~p)))
           val width = Math.sqrt (Real.max (r, 1.0) * (1.0 - p)) / p
         in latticeEntropy (logPmf par) (a, b) width end)
    fun mode (par as { r, p }) =
      (check par;
       if r <= 1.0 then 0
       else
         let val m = Real.realFloor ((r - 1.0) * (1.0 - p) / p)
         in if m < real intCap then Real.floor m
            else raise Domain "mode does not fit a 32-bit int" end)
    fun support (par as { r, p }) =
      (check par; (0, if p >= 1.0 then SOME 0 else NONE))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  (* The number of marked items in `draws` items taken without replacement
     from `total` items of which `successes` are marked. *)
  structure Hypergeometric =
  struct
    type rng = rng
    type param = { total : int, successes : int, draws : int }
    fun check { total, successes, draws } =
      if total >= 0 andalso successes >= 0 andalso successes <= total
         andalso draws >= 0 andalso draws <= total
      then ()
      else raise Domain "need 0 <= successes <= total and 0 <= draws <= total"
    fun bounds ({ total, successes, draws } : param) =
      (Int.max (0, draws - (total - successes)), Int.min (draws, successes))
    (* ln of the mass function at a real k, for a support of more than one
       point: Bin (successes, f) at k times Bin (total - successes, f) at
       draws - k over Bin (total, f) at draws, with f = draws / total, for
       which the three binomial terms do not cancel. The parts that do not
       depend on k are computed once. *)
    fun logPmf ({ total, successes, draws } : param) =
      let
        val n = real total
        val m = real successes
        val d = real draws
        val f = d / n
        val g = real (total - draws) / n
        val lnf = Math.ln f
        val lng = Math.ln g
        fun term (a, b) = lnBinomialTerm (a, b, f, g, lnf, lng)
        val whole = term (d, n - d)
        val rest = n - m
      in
        fn k => term (k, m - k) + term (d - k, rest - (d - k)) - whole
      end
    fun logPdf par =
      let
        val () = check par
        val (lo, hi) = bounds par
        val lp = if lo = hi then (fn _ => 0.0) else logPmf par
      in fn k => if k < lo orelse k > hi then negInf else lp (real k) end
    fun pdf par =
      let val lp = logPdf par
      in fn k => let val l = lp k
                 in if l > negInf then Math.exp l else 0.0 end end
    (* Each tail is summed term by term, so a call costs O(size of the
       support) and neither tail is formed as 1 minus the other. *)
    fun cdf par k =
      let val () = check par
          val (lo, hi) = bounds par
      in
        if k < lo then 0.0 else if k >= hi then 1.0
        else atMost1 (sumFromTo (pdf par) (lo, k))
      end
    fun sf par k =
      let val () = check par
          val (lo, hi) = bounds par
      in
        if k < lo then 1.0 else if k >= hi then 0.0
        else atMost1 (sumFromTo (pdf par) (k + 1, hi))
      end
    fun mean (par as { total, successes, draws }) =
      (check par;
       if total = 0 then 0.0 else real draws * real successes / real total)
    fun variance (par as { total, successes, draws }) =
      (check par;
       if total <= 1 then 0.0
       else
         let val n = real total
             val f = real successes / n
         in real draws * f * (1.0 - f) * (n - real draws) / (n - 1.0) end)
    (* d k (n - k) (n - d), the product both shape formulas share; the
       formulas are split into small steps because the Poly/ML arm64 code
       generator fails on one deep real expression *)
    fun spread ({ total, successes, draws } : param) =
      let val n = real total
          val k = real successes
          val d = real draws
      in (n, k * (n - k), d * (n - d)) end
    fun skewness par =
      let val () = check par
          val (n, kk, dd) = spread par
          val k = real (#successes par)
          val d = real (#draws par)
          val num = (n - 2.0 * k) * (n - 2.0 * d)
      (* + 0.0: a symmetric case gives +0, never ~0 *)
      in ratio (num * Math.sqrt (n - 1.0), Math.sqrt (kk * dd) * (n - 2.0))
         + 0.0 end
    fun kurtosis par =
      let val () = check par
          val (n, kk, dd) = spread par
          val w = kk * dd
          val b = n * (n + 1.0) - 6.0 * (kk + dd)
          val num = (n - 1.0) * n * n * b + 6.0 * w * (5.0 * n - 6.0)
      in ratio (num, w * (n - 2.0) * (n - 3.0)) end
    (* one pass along the running sum of the smaller tail *)
    fun quantile par q =
      let
        val () = (check par; checkQ q)
        val (lo, hi) = bounds par
      in
        if q <= 0.0 then lo
        else if q >= 1.0 then hi
        else scanQuantile (pdf par, cdf par) (lo, hi) q
      end
    (* Deals the items one at a time, so a draw spends min (draws, total -
       draws) uniforms: taking `draws` items leaves `total - draws` behind,
       and the marked ones left behind determine the marked ones taken. *)
    fun sample (par as { total, successes, draws }) s =
      let
        val () = check par
        val flip = draws > total - draws
        val m = if flip then total - draws else draws
        fun deal (i, k, s) =
          if i >= m then (k, s)
          else
            let val (u, s') = R.real01 s
            in deal (i + 1,
                     if u * real (total - i) < real (successes - k)
                     then k + 1 else k, s')
            end
        val (k, s') = deal (0, 0, s)
      in (if flip then successes - k else k, s') end
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun entropy par =
      let
        val () = check par
        val (lo, hi) = bounds par
        val v = variance par
        (* counting the unmarked items, or those left behind, instead gives
           the same entropy; with the smaller counts the mean is at most
           about 4 v *)
        val { total, successes, draws } = par
        val small =
          { total = total, successes = Int.min (successes, total - successes),
            draws = Int.min (draws, total - draws) }
        val top = real (#2 (bounds small))
      in
        if lo = hi then 0.0
        else if v >= 1.0E8 then nearNormalEntropy (Math.ln v, skewness par)
        else
          let val lp = logPmf small
          in latticeEntropy (fn k => if k > top then negInf else lp k)
               (window (0.0, top) (mean small, Math.sqrt v)) (Math.sqrt v) end
      end
    fun mode (par as { total, successes, draws }) =
      let val () = check par
          val (lo, hi) = bounds par
          val m = Real.realFloor ((real draws + 1.0) * (real successes + 1.0)
                                  / (real total + 2.0))
      in if m <= real lo then lo else if m >= real hi then hi
         else Real.floor m end
    fun support par =
      let val () = check par
          val (lo, hi) = bounds par
      in (lo, SOME hi) end
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  (* Every integer in [lo, hi] with equal probability. *)
  structure DiscreteUniform =
  struct
    type rng = rng
    type param = { lo : int, hi : int }
    fun check { lo, hi } =
      if lo <= hi then () else raise Domain "lo must be at most hi"
    (* the number of points, as a real: hi - lo + 1 may not fit an int *)
    fun count ({ lo, hi } : param) = real hi - real lo + 1.0
    fun pdf (par as { lo, hi }) k =
      (check par; if k < lo orelse k > hi then 0.0 else 1.0 / count par)
    fun logPdf (par as { lo, hi }) k =
      (check par;
       if k < lo orelse k > hi then negInf else 0.0 - Math.ln (count par))
    fun cdf (par as { lo, hi }) k =
      (check par;
       if k < lo then 0.0 else if k >= hi then 1.0
       else (real k - real lo + 1.0) / count par)
    fun sf (par as { lo, hi }) k =
      (check par;
       if k < lo then 1.0 else if k >= hi then 0.0
       else (real hi - real k) / count par)
    fun quantile (par as { lo, hi }) q =
      (check par; checkQ q;
       if q <= 0.0 then lo
       else if q >= 1.0 then hi
       else
         let
           val c = count par
           val j = Real.realCeil (q * c) - 1.0
           val j = if j < 0.0 then 0.0 else if j > c - 1.0 then c - 1.0 else j
           val k0 = if real lo + j >= real hi then hi
                    else Real.floor (real lo + j)
           fun down (k, fuel) =
             if fuel > 0 andalso k > lo andalso cdf par (k - 1) >= q
             then down (k - 1, fuel - 1) else k
           fun up (k, fuel) =
             if fuel > 0 andalso k < hi andalso cdf par k < q
             then up (k + 1, fuel - 1) else k
         in down (up (k0, 4), 4) end)
    fun sample (par as { lo, hi }) s = (check par; R.intRange (lo, hi) s)
    fun sampleN par n s = (check par; drawN (sample par) n s)
    fun mean (par as { lo, hi }) = (check par; 0.5 * (real lo + real hi))
    fun variance par =
      let val () = check par
          val c = count par
      in (c * c - 1.0) / 12.0 end
    fun skewness par =
      (check par; if count par > 1.0 then 0.0 else nan)
    fun kurtosis par =
      let val () = check par
          val c2 = count par * count par
      in ratio (~6.0 * (c2 + 1.0), 5.0 * (c2 - 1.0)) end
    fun entropy par = (check par; Math.ln (count par))
    (* every point is a mode; the smallest is reported *)
    fun mode (par as { lo, hi }) = (check par; lo)
    fun support (par as { lo, hi }) = (check par; (lo, SOME hi))
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end

  (* Index k in 0 .. n-1 with probability w_k / sum w, for a vector w of
     non-negative weights that need not sum to 1. *)
  structure Categorical =
  struct
    type rng = rng
    type param = real vector
    type table = { prob : real vector, alias : int vector }
    (* validates the weights and returns their sum *)
    fun total (w : param) =
      let
        val () = if Vector.length w > 0 then ()
                 else raise Domain "the weight vector must not be empty"
        val t =
          Vector.foldl
            (fn (x, acc) =>
               if x >= 0.0 andalso Real.isFinite x then acc + x
               else raise Domain "weights must be finite and non-negative")
            0.0 w
      in
        if t > 0.0 andalso Real.isFinite t then t
        else raise Domain "the weights must have a positive finite sum"
      end
    fun inRange (w : param, k) = k >= 0 andalso k < Vector.length w
    fun pdf w k =
      let val t = total w
      in if inRange (w, k) then Vector.sub (w, k) / t else 0.0 end
    fun logPdf w k =
      let val p = pdf w k in if p > 0.0 then Math.ln p else negInf end
    fun partial (w : param) (a, b) =
      sumFromTo (fn i => Vector.sub (w, i)) (a, b)
    fun cdf w k =
      let val t = total w
          val last = Vector.length w - 1
      in
        if k < 0 then 0.0 else if k >= last then 1.0
        else atMost1 (partial w (0, k) / t)
      end
    fun sf w k =
      let val t = total w
          val last = Vector.length w - 1
      in
        if k < 0 then 1.0 else if k >= last then 0.0
        else atMost1 (partial w (k + 1, last) / t)
      end
    (* the first and last index of positive weight *)
    fun ends (w : param) =
      let
        val last = Vector.length w - 1
        fun up i = if i >= last orelse Vector.sub (w, i) > 0.0 then i else up (i + 1)
        fun down i = if i <= 0 orelse Vector.sub (w, i) > 0.0 then i else down (i - 1)
      in (up 0, down last) end
    (* one pass along the running sum of the smaller tail *)
    fun quantile w q =
      let
        val t = (checkQ q; total w)
        val (lo, hi) = ends w
      in
        if q <= 0.0 then lo
        else if q >= 1.0 then hi
        else scanQuantile (fn k => Vector.sub (w, k) / t, cdf w) (lo, hi) q
      end
    (* Alias table: Walker (1977) as built in linear time by Vose, "A linear
       algorithm for generating random numbers with a given distribution",
       IEEE Trans. Software Eng. 17 (1991). Column i keeps index i with
       probability prob[i] and otherwise yields alias[i]. *)
    fun prepare (w : param) : table =
      let
        val t = total w
        val n = Vector.length w
        val scaled = Array.tabulate (n, fn i => Vector.sub (w, i) / t * real n)
        val prob = Array.array (n, 1.0)
        val alias = Array.tabulate (n, fn i => i)
        fun split (i, small, large) =
          if i < 0 then (small, large)
          else if Array.sub (scaled, i) < 1.0 then split (i - 1, i :: small, large)
          else split (i - 1, small, i :: large)
        fun pair (l :: small, g :: large) =
              let
                val pl = Array.sub (scaled, l)
                val pg = Array.sub (scaled, g) + pl - 1.0
              in
                Array.update (prob, l, pl);
                Array.update (alias, l, g);
                Array.update (scaled, g, pg);
                if pg < 1.0 then pair (g :: small, large)
                else pair (small, g :: large)
              end
          | pair _ = ()   (* leftovers keep prob 1 *)
      in
        pair (split (n - 1, [], []));
        { prob = Array.vector prob, alias = Array.vector alias }
      end
    (* O(1): a uniform column, then a uniform in [0, 1) against its cut. *)
    fun sampleWith ({ prob, alias } : table) s =
      let
        val (i, s1) = R.intRange (0, Vector.length prob - 1) s
        val (u, s2) = R.real01 s1
      in (if u < Vector.sub (prob, i) then i else Vector.sub (alias, i), s2) end
    fun sampleWithN t n s = drawN (sampleWith t) n s
    (* `sample` builds the table for one draw, which is O(n); `sampleN` builds
       it once. Both give the stream of `sampleWith (prepare w)`. *)
    fun sample w s = sampleWith (prepare w) s
    fun sampleN w n s = sampleWithN (prepare w) n s
    (* sum over k of p_k (k - c)^j *)
    fun moment (w : param, t) (c, j : int) =
      let
        fun pow (x, 0) = 1.0
          | pow (x, i) = x * pow (x, i - 1)
      in
        sumFromTo (fn k => Vector.sub (w, k) / t * pow (real k - c, j))
                  (0, Vector.length w - 1)
      end
    fun mean w = moment (w, total w) (0.0, 1)
    fun central (w, j) =
      let val t = total w
          val m = moment (w, t) (0.0, 1)
      in moment (w, t) (m, j) end
    fun variance w = central (w, 2)
    fun skewness w =
      let val v = variance w
      in if v > 0.0 then central (w, 3) / v / Math.sqrt v else nan end
    fun kurtosis w =
      let val v = variance w
      in if v > 0.0 then central (w, 4) / v / v - 3.0 else nan end
    fun entropy w =
      let val t = total w
      in 0.0 - Vector.foldl (fn (x, acc) => acc + xlogx (x / t)) 0.0 w end
    (* the first index of the largest weight *)
    fun mode w =
      let
        val _ = total w
        val (best, _, _) =
          Vector.foldl
            (fn (x, (bi, bx, i)) =>
               if x > bx then (i, x, i + 1) else (bi, bx, i + 1))
            (0, Vector.sub (w, 0), 0) w
      in best end
    fun support w =
      let val _ = total w
          val (lo, hi) = ends w
      in (lo, SOME hi) end
    (* not inlined: see opaque *)
    val mean = opaque mean
    val variance = opaque variance
    val skewness = opaque skewness
    val kurtosis = opaque kurtosis
    val entropy = opaque entropy
  end
end

structure Distrib = DistribFn (SplitMix64)
