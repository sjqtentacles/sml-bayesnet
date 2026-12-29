signature BAYESNET =
sig
  type var = string
  type cpt = real array array
  (* `cpts` follows `order`: the i-th table belongs to the i-th variable.
     `parents` is looked up by name and may be in any order, with exactly one
     entry per variable; otherwise the functions below raise Fail. *)
  type net = { order : var list, parents : (var * var list) list, cpts : cpt list }

  (* Raised when the evidence has probability zero (it is impossible or
     contradictory), so nothing can be conditioned on it. *)
  exception ZeroEvidence

  (* The classic 3-node sprinkler network fixture. *)
  val sprinkler : unit -> net

  (* The joint probability of a *complete* assignment (every variable in the
     net assigned a boolean), by the chain rule over the CPTs. The assignment
     may be given in any order; raises Fail if a variable is missing,
     unknown or listed twice. *)
  val jointProb : net -> (var * bool) list -> real

  (* The marginal probability P(queryVar = queryVal) (no evidence). *)
  val marginal : net -> var -> bool -> real

  (* Conditional probability P(queryVar = queryVal | evidence) by exact
     enumeration, where `evidence` is an arbitrary list of (var, bool)
     observations. With an empty evidence list this equals `marginal`.
     Raises ZeroEvidence if the evidence has probability zero.

     NOTE: this is a BREAKING change from the previous
     `query : net -> var -> bool -> real`, which hardcoded the evidence to
     "the last variable is true". Pass that explicitly now, e.g.
     `query net "Rain" true [("WetGrass", true)]`. *)
  val query : net -> var -> bool -> (var * bool) list -> real

  (* The most probable joint assignment of all variables given the evidence
     (the MAP assignment), returned in `order`, together with its posterior
     probability. Raises ZeroEvidence if the evidence has probability zero. *)
  val mostProbable : net -> (var * bool) list -> (var * bool) list * real
end
