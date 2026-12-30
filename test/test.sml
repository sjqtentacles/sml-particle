structure Tests = struct open Harness structure P = Particle

fun run () = let
  val () = section "particle vs Kalman (true state = 1.0)"
  val (k, p) = P.compareKalman ()
  val () = checkRealTol 0.1 "kalman  estimate near 1" (1.0, k)
  val () = checkRealTol 0.3 "particle estimate near 1" (1.0, p)

  val () = section "filterStep single observation"
  val fs = P.filterStep 1.0 0.0
  val () = check "filterStep shifts toward obs" (fs > 0.3)

  (* ---- weighted statistics ---- *)
  val () = section "weighted statistics"
  val vals = [1.0, 2.0, 3.0, 4.0]
  val wUnif = [0.25, 0.25, 0.25, 0.25]
  val () = checkRealTol 1E~9 "uniform weighted mean = 2.5" (2.5, P.weightedMean vals wUnif)
  (* variance of {1,2,3,4} (population) = 1.25 *)
  val () = checkRealTol 1E~9 "uniform weighted var = 1.25" (1.25, P.weightedVariance vals wUnif)
  (* skewed weights toward 4.0 *)
  val wSkew = [0.1, 0.1, 0.1, 0.7]
  val () = check "skewed mean > 3" (P.weightedMean vals wSkew > 3.0)

  val () = section "effective sample size"
  (* uniform weights over N => ESS = N *)
  val () = checkRealTol 1E~9 "ESS uniform = 4" (4.0, P.effectiveSampleSize wUnif)
  (* a single dominating weight => ESS ~ 1 *)
  val () = checkRealTol 1E~6 "ESS degenerate ~ 1" (1.0, P.effectiveSampleSize [1.0,0.0,0.0,0.0])

  (* ---- determinism: same seed => identical result ---- *)
  val () = section "fixed-seed determinism"
  val obs = [1.0, 0.9, 1.1, 1.0]
  val a1 = P.runSIR obs 0.0 0wx1234
  val a2 = P.runSIR obs 0.0 0wx1234
  val () = check "same seed => identical" (Real.== (a1, a2))
  val b1 = P.runSIR obs 0.0 0wx9999
  val () = check "different seed => (usually) different" (not (Real.== (a1, b1)))

  (* ---- trace records: weights normalized, ESS within bounds ---- *)
  val () = section "trace invariants"
  val params = { n = 100, q = 0.01, r = 0.1, initVar = 1.0 }
  val trace = P.runSIRTrace params obs 0.0 0wx2024
  val () = checkInt "one step per obs" (4, List.length trace)
  val () = List.app (fn (st : P.step) =>
    let val sumW = List.foldl op+ 0.0 (#weights st)
    in check "weights sum to 1" (Real.abs (sumW - 1.0) <= 1E~6) end) trace
  val () = List.app (fn (st : P.step) =>
    check "ESS in (0, N]" (#ess st > 0.0 andalso #ess st <= 100.0 + 1E~6)) trace
  val () = List.app (fn (st : P.step) =>
    checkInt "particle count = N" (100, List.length (#particles st))) trace

  (* ---- convergence: final mean tracks the true state ---- *)
  val () = section "convergence"
  val longObs = List.tabulate (30, fn _ => 2.0)
  val est = P.runSIRWith params longObs 0.0 0wx55
  val () = checkRealTol 0.4 "converges to 2.0" (2.0, est)

  (* ---- configurable N: bigger N reduces estimator spread ---- *)
  val () = section "configurable N"
  val smallP = { n = 20,  q = 0.01, r = 0.1, initVar = 1.0 }
  val bigP   = { n = 500, q = 0.01, r = 0.1, initVar = 1.0 }
  val eSmall = P.runSIRWith smallP longObs 0.0 0wx7
  val eBig   = P.runSIRWith bigP   longObs 0.0 0wx7
  val () = check "small N produces a finite estimate" (Real.isFinite eSmall)
  val () = checkRealTol 0.5 "big N near truth" (2.0, eBig)

  (* ---- bad parameters and observations are rejected ---- *)
  val () = section "parameter validation"
  val nan = 0.0 / 0.0
  val inf = Real.posInf
  fun ps (n, q, r, initVar) = { n = n, q = q, r = r, initVar = initVar }
  fun rejects name p =
    check name ((ignore (P.runSIRWith p [1.0, 1.0] 0.0 0w1); false)
                handle P.InvalidParams _ => true | _ => false)
  val () = rejects "n = 0" (ps (0, 0.01, 0.1, 1.0))
  val () = rejects "n < 0" (ps (~1, 0.01, 0.1, 1.0))
  val () = rejects "q < 0" (ps (20, ~0.01, 0.1, 1.0))
  val () = rejects "q NaN" (ps (20, nan, 0.1, 1.0))
  val () = rejects "r = 0" (ps (20, 0.01, 0.0, 1.0))
  val () = rejects "r < 0" (ps (20, 0.01, ~0.1, 1.0))
  val () = rejects "r infinite" (ps (20, 0.01, inf, 1.0))
  val () = rejects "initVar < 0" (ps (20, 0.01, 0.1, ~1.0))
  val () = rejects "initVar infinite" (ps (20, 0.01, 0.1, inf))
  val () = check "n < 0 rejected without observations"
             ((ignore (P.runSIRTrace (ps (~1, 0.01, 0.1, 1.0)) [] 0.0 0w1); false)
              handle P.InvalidParams _ => true | _ => false)
  val () = checkReal "n = 0 without observations returns x0"
             (3.0, P.runSIRWith (ps (0, 0.01, 0.1, 1.0)) [] 3.0 0w1)
  val () = check "q = 0 and n = 1 are allowed"
             (Real.isFinite (P.runSIRWith (ps (1, 0.0, 0.1, 1.0)) [1.0] 0.0 0w1))

  val () = section "observation validation"
  fun badObs obs =
    (ignore (P.runSIRTrace params obs 0.0 0wx2024); ~1)
    handle P.InvalidObservation i => i | _ => ~2
  val () = checkInt "NaN observation" (1, badObs [1.0, nan, 1.0])
  val () = checkInt "+inf observation" (0, badObs [inf, 1.0])
  val () = checkInt "-inf observation" (2, badObs [1.0, 1.0, Real.negInf])
  val () = checkInt "finite observations" (~1, badObs [1.0, 1.0])

  (* ---- the Kalman reference uses the caller's parameters ---- *)
  val () = section "runKalmanWith"
  val kp = ps (5000, 1.0, 0.5, 4.0)
  val kobs = [1.0, 2.0, 0.5]
  (* gains 10/11, 32/43, 118/161 by hand; the final mean is exactly 19/23 *)
  val () = checkRealTol 1E~9 "exact posterior mean" (19.0 / 23.0, P.runKalmanWith kp kobs 0.0)
  val () = checkRealTol 0.05 "particle filter agrees"
             (P.runKalmanWith kp kobs 0.0, P.runSIRWith kp kobs 0.0 0w7)
  val () = checkReal "runKalman = runKalmanWith defaultParams"
             (P.runKalman kobs 0.0, P.runKalmanWith P.defaultParams kobs 0.0)
  val () = check "runKalmanWith rejects r = 0"
             ((ignore (P.runKalmanWith (ps (1, 1.0, 0.0, 1.0)) kobs 0.0); false)
              handle P.InvalidParams _ => true | _ => false)

  val () = section "weighted statistics need equal lengths"
  fun unequal f = (ignore (f ()); false) handle ListPair.UnequalLengths => true
  val () = check "mean, extra weight" (unequal (fn () => P.weightedMean [2.0] [0.5, 0.5]))
  val () = check "mean, extra value" (unequal (fn () => P.weightedMean [2.0, 3.0] [0.5]))
  val () = check "variance, extra weight" (unequal (fn () => P.weightedVariance [2.0] [0.5, 0.5]))
  val () = checkReal "zero total weight" (0.0, P.weightedMean [2.0] [0.0])

in Harness.run () end end
