signature PARTICLE =
sig
  (* Model / filter parameters for the 1-D random-walk tracker:
       x_{t+1} = x_t + w,  w ~ N(0, q)     (process)
       z_t     = x_t + v,  v ~ N(0, r)     (measurement)
     n         = particle count
     initVar   = variance of the initial particle cloud around x0 *)
  type params = { n : int, q : real, r : real, initVar : real }

  (* q=0.01, r=0.1, n=200, initVar=1.0 *)
  val defaultParams : params

  (* The result of one SIR step (post-resample, weights are uniform after
     resampling so we report the PRE-resample weights and summaries). *)
  type step =
    { particles : real list   (* resampled particles *)
    , weights   : real list   (* normalized pre-resample weights *)
    , mean      : real         (* weighted mean estimate *)
    , ess       : real }       (* effective sample size *)

  (* Raised by the runners unless n >= 1, q >= 0, r > 0, initVar >= 0 and all
     three reals are finite (n = 0 is allowed when there are no observations). *)
  exception InvalidParams of string

  (* Raised by the SIR runners, before any filtering, if an observation is NaN
     or infinite; carries its 0-based index. *)
  exception InvalidObservation of int

  (* ---- weighted statistics ----
     The values and weights must have the same length, or
     ListPair.UnequalLengths is raised. If the weights sum to zero the result
     is 0.0. *)
  val weightedMean     : real list -> real list -> real   (* values weights *)
  val weightedVariance : real list -> real list -> real
  val effectiveSampleSize : real list -> real             (* normalized weights *)

  (* ---- filters ---- *)

  (* Run an SIR filter with explicit params; returns the final weighted mean. *)
  val runSIRWith : params -> real list -> real -> Word64.word -> real
  (* Run with defaultParams. *)
  val runSIR     : real list -> real -> Word64.word -> real
  (* Run and return the per-observation step record trace. *)
  val runSIRTrace: params -> real list -> real -> Word64.word -> step list
  (* 1-D Kalman filter for the same model and parameters (n is ignored), final
     estimate: the exact answer that runSIRWith approximates. *)
  val runKalmanWith : params -> real list -> real -> real
  (* Run with defaultParams. *)
  val runKalman  : real list -> real -> real

  (* ---- legacy convenience ---- *)
  val filterStep    : real -> real -> real
  val compareKalman : unit -> real * real
end
