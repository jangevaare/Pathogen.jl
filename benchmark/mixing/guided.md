# A joint update of one infection date and its source

This experimental benchmark targets the fitted SIR PhyloILM example.
It needs one initially infectious host with an initial sample, zero
outside hazard, no network prior, JC69abs, a sequence for every case,
continuous windows and a fixed set of infections. It works with the
cases in the fit. The original simulation had additional infections
whose samples never arrived. This update cannot add them.

## Proposal

One ordinary sweep updates risk and substitution parameters, then uses
the [SIR time update](sir_times.md) with linked groups, a 0.5-wide
infection interval and 80 attempts to reverse an edge. Before the usual
single-parent proposal, choose an acquired recipient i uniformly, with
replacement. Keep all other acquisition dates, parents, parameters,
removals and samples fixed. Write x = (t, j) for i's infection time and
source and L(x) for the sequence likelihood.

Leave i unchanged if the move would need to change the tree's first
event. Restrict t to be after the earliest other finite event, including
removals. The ordinary SIR updates can still change the first event.
Intersect the reporting interval with i's removal and the earliest
acquisition by one of i's children. Remove the incoming parent constraint.
The remaining tree cannot cycle because every allowed parent precedes i,
who must in turn precede every child.

For a fixed legal pair, the epidemic density including sources is

    q(t, j) ∝ exp(f(t)) w[j,i] 1(I[j] < t < R[j]).

Here f is minus the integrated total hazard, and w is the fixed source
rate. The first-event total and all other selected jump rates are constant.
The same piecewise linear log density applies as for a fixed parent.
Between successive knots every source with positive rate has constant
eligibility. Add the log of the sum of eligible rates to that segment's
log mass. Omit segments with zero incoming rate. Draw a date from these
masses and a source proportional to its eligible rate. Both directions
use the same deterministic reference time in the interval and the same
fixed remainder. An invalid rounded draw leaves the entire attempt in place.

## Using sequences to choose among candidates

Combine the current x with K−1 independent draws from q. Choose an entry
y with probability proportional to a positive deterministic weight A(y).
With the current entry included, the resulting transition is reversible
for q times A. For different x and y the forward density is

    (K−1) q(y) A(y) E[1 / (A(x) + A(y) + Σ A(Z))],

where the sum is over K−2 independent draws from q. The expectation is
the same after exchanging x and y. To target q times the actual sequence
likelihood, accept the selected pair using the log ratio

    log L(y) − log L(x) − log A(y) + log A(x).

The full Pathogen sequence likelihood supplies L, even when the guide
appears exact. The correction still works if the guide is approximate.
An incumbent selection is a self-transition. The counters distinguish
these selections from new evaluations, accepted pairs and changed sources.
After a change, rebuild the marginal epidemic score, all source terms and
the replay workspace before the next ordinary parent update.

### Checking several updates together

The `_path` option saves a full-tree calculation for each intermediate
state. It chooses the recipients independently with replacement. For
a path from x to y, consider its exact reversal with recipient order
reversed. Those two scan probabilities are identical. For step r, write
Δᵣ for the proposed minus current log guide score in that step's pool.
The reverse step holds exactly the same other dates and parents fixed.
Its reverse-to-forward ratio is the epidemic density before the step
divided by the density after it, times exp(−Δᵣ). A self-transition
contributes a factor of one. The epidemic factors telescope over the path.
Accept the final state with log ratio

    log L(y) − log L(x) − Σ Δᵣ.

There is no need for all the local guides to define one common density.
One fresh full-tree evaluation at y suffices. Rejecting discards the
entire path. The guide counters record accepted internal changes, including
changes subsequently undone, and distinguish them from final decisions.
The tests enumerate this construction with two different, deliberately
imperfect conditional guides.

## Calculating the weights

The [JC69 guide](graft.jl) removes i's incoming edge and date, leaving
two trees. One contains the initial host and all unaffected observations.
The other contains i's sample, its descendants and their samples. On each
host timeline, a transmission is a fork and an observation constrains
the nucleotide at the sampling date. Propagate likelihood messages from
the leaves and from the root through the unaffected tree once per pool.

For a proposed graft point (t,j) and a single sequence site, multiply
the messages from the past and future of j at t, then normalize the
four values. This is the conditional state distribution at the graft
point given the unaffected observations. Even a source whose last
sample precedes t contributes information through the past message.
Propagate the detached subtree's likelihood back to t. Its dot product
with the conditional distribution gives the site weight, up to a factor
constant across proposals. Sum log weights across sites. A numerical
floor keeps weights positive. All candidates including the incumbent
use the same messages. No messages are shared between pools.

The tests compare contrasts against fresh full-tree likelihoods, rebuild
the guide after changing the incumbent, check a two-interval epidemic
conditional by hand, enumerate a small example with an intentionally
imperfect guide, and check restart and saved scores in both PhyloILM
fixtures. This is a benchmark of one specialized proposal. It does not
provide a generic likelihood replacement for user substitution models.
