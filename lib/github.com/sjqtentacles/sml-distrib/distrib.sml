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
  end
end

structure Distrib = DistribFn (SplitMix64)
