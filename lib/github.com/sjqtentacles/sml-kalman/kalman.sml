(* kalman.sml -- linear Kalman filter + recursive least squares over sml-matrix.

   Everything is expressed with the dense real-matrix operations of the vendored
   `structure Matrix`: `mul`, `add`, `sub'`, `transpose`, `scale`,
   `identity`, and the scalar accessor `sub`. Column vectors are n x 1
   matrices. The implementation is a direct transcription of the standard
   Kalman recursions, with the covariance updates in Joseph form, so it is
   deterministic and identical on both compilers. *)

structure Kalman :> KALMAN =
struct
  structure M = Matrix

  type state = { x : M.t, p : M.t }
  type model = { f : M.t, b : M.t, q : M.t, h : M.t, r : M.t }

  fun colVec xs = M.fromRows (List.map (fn x => [x]) xs)
  fun toList v = List.map (fn row => hd row) (M.toRows v)

  fun predict ({ f, b, q, ... } : model) u ({ x, p } : state) : state =
    let
      val x' = M.add (M.mul (f, x), M.mul (b, u))
      val p' = M.add (M.mul (M.mul (f, p), M.transpose f), q)
    in { x = x', p = p' } end

  (* (I - k h) p (I - k h)^T + k r k^T, symmetrised. Equal to (I - k h) p in
     exact arithmetic for the optimal gain k, but a sum of two positive
     semidefinite terms, so a diffuse p does not cancel to zero. *)
  fun joseph (p, k, h, r) =
    let
      val ikh = M.sub' (M.identity (M.rows p), M.mul (k, h))
      val p' = M.add (M.mul (M.mul (ikh, p), M.transpose ikh),
                      M.mul (M.mul (k, r), M.transpose k))
    in M.scale 0.5 (M.add (p', M.transpose p')) end

  (* x with x s = a, for a symmetric positive definite s (m x m) and a (n x m),
     by an L D L^T factorisation of s. Matrix.inv is not used because it
     rejects every pivot below the absolute 1E~9, whatever the units of s.
     Here a pivot is singular when it is rounding noise next to its own
     diagonal entry; one above Matrix.eps is always accepted, as before. *)
  fun divSym (a, s) =
    let
      val m = M.rows s
      val l = M.identity m
      val d = Array.array (m, 0.0)
      fun sum (from, to, f) =
        let fun go (i, acc) = if i >= to then acc else go (i + 1, acc + f i)
        in go (from, 0.0) end
      fun upto (i, to, f) = if i >= to then () else (f i; upto (i + 1, to, f))
      val tol = 1E~15 * Real.fromInt m
      val () = upto (0, m, fn j =>
        let
          val sjj = M.sub (s, j, j)
          val dj = sjj - sum (0, j, fn k =>
                     M.sub (l, j, k) * M.sub (l, j, k) * Array.sub (d, k))
          val () = if dj <= 0.0 orelse (dj <= tol * sjj andalso dj <= M.eps)
                   then raise M.Singular else ()
        in
          Array.update (d, j, dj);
          upto (j + 1, m, fn i =>
            M.update (l, i, j,
              (M.sub (s, i, j) - sum (0, j, fn k =>
                 M.sub (l, i, k) * M.sub (l, j, k) * Array.sub (d, k))) / dj))
        end)
      val x = M.zeros (M.rows a, m)
    in
      upto (0, M.rows a, fn i =>
        ( upto (0, m, fn j =>                                  (* y L^T = a *)
            M.update (x, i, j,
              M.sub (a, i, j) - sum (0, j, fn k => M.sub (x, i, k) * M.sub (l, j, k))))
        ; upto (0, m, fn j =>
            M.update (x, i, j, M.sub (x, i, j) / Array.sub (d, j)))
        ; upto (0, m, fn c =>                                  (* x L = y / D *)
            let val j = m - 1 - c
            in
              M.update (x, i, j,
                M.sub (x, i, j)
                - sum (j + 1, m, fn k => M.sub (x, i, k) * M.sub (l, k, j)))
            end) ));
      x
    end

  fun update ({ h, r, ... } : model) z ({ x, p } : state) : state =
    let
      val ht = M.transpose h
      val y = M.sub' (z, M.mul (h, x))                  (* innovation *)
      val s = M.add (M.mul (M.mul (h, p), ht), r)       (* innovation cov *)
      val k = divSym (M.mul (p, ht), s)                 (* Kalman gain *)
      val x' = M.add (x, M.mul (k, y))
    in { x = x', p = joseph (p, k, h, r) } end

  fun step (m : model) { u, z } st = update m z (predict m u st)

  structure RLS =
  struct
    type estimator = { theta : M.t, p : M.t }

    fun init n delta = { theta = M.zeros (n, 1), p = M.scale delta (M.identity n) }

    fun update lambda ({ theta, p } : estimator) { phi, y } : estimator =
      let
        val phiT = M.transpose phi                       (* 1 x n *)
        val pphi = M.mul (p, phi)                         (* n x 1 *)
        val denom = lambda + M.sub (M.mul (phiT, pphi), 0, 0)
        val k = M.scale (1.0 / denom) pphi                (* gain, n x 1 *)
        val pred = M.sub (M.mul (phiT, theta), 0, 0)
        val err = y - pred
        val theta' = M.add (theta, M.scale err k)
        (* `joseph` for a single regressor, by rank-one updates in O(n^2) *)
        val a = M.sub' (p, M.mul (k, M.mul (phiT, p)))    (* (I - k phi^T) p *)
        val kT = M.transpose k
        val j = M.add (M.sub' (a, M.mul (M.mul (a, phi), kT)),
                       M.scale lambda (M.mul (k, kT)))
        val p' = M.scale (0.5 / lambda) (M.add (j, M.transpose j))
      in { theta = theta', p = p' } end

    fun coeffs ({ theta, ... } : estimator) =
      List.map (fn row => hd row) (M.toRows theta)
  end
end
