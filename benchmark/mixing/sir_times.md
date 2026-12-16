# Why the SIR time update works

Consider one SIR history with fixed parameters, fixed parents, no additional
network prior and fixed event presence. Write Iᵢ and Rᵢ for infection and
removal, replacing absent dates by +∞ in the algebra. Initial dates are −∞.
The outside hazard is εᵢ, removal rate is γᵢ and wⱼᵢ is the static rate from j
to i, including susceptibility, the pair kernel and transmissibility.
All rates must be finite and nonnegative, and wᵢᵢ is zero.

For A and B the first and last finite dates, Pathogen's epidemic log
likelihood is

    Σ log λᵢ + Σ log γⱼ − log H₀ − ∫[A,B] H(t) dt

The sums run over finite infections and removals respectively. Here λᵢ
is the total infection rate just before i's infection. H₀ is the initial
total hazard, and the total hazard at any time is

    H(t) = Σ εᵢ 1(t < Iᵢ) + Σ γⱼ 1(Iⱼ ≤ t < Rⱼ)
         + Σ wⱼᵢ 1(Iⱼ ≤ t < Rⱼ, t < Iᵢ).

The first jump contributes log(rate/H₀), including when a removal is first.
There is no survival term beyond B. A history with no finite dates has
likelihood one and no date updates. The conditional probability of i's
selected source is its rate divided by λᵢ. This cancels λᵢ in the joint
density. All selected rates stay constant while the parental constraints
hold. Consequently the time conditional has log density −∫H plus a constant
on the legal region. This cancellation fails with an additional network
prior or a marginalized parent. The implementation rejects those settings.

## A piecewise linear log density

Extend the integral at both ends to fixed dates enclosing all moves. In
the extended intervals the hazard is H₀ before A and Hf after B. Hf must
include the outside hazards and incoming rates for remaining susceptibles
and removals of still infectious people. The replay matrix retains some
historical columns, so summing it would give the wrong final hazard.

For a displacement δ the endpoint contribution to the derivative of the
log density is +H₀ A′ − Hf B′. Add it **once**. Between knots, the remaining
slope for one infection at x is

    γⱼ − εⱼ + Σ wⱼₖ 1(x < Iₖ) − Σ wₖⱼ 1(Iₖ < x < Rₖ).

For a removal at x it is

    −γⱼ − Σ wⱼₖ 1(x < Iₖ).

The first derivative changes when x crosses another infection, removal,
or the extremal fixed dates. A sole finite event is uniform. For example,
take initial case 1 and other infections at x and 2, both with parent 1.
Let removals be 5, 8 and 6, all γ = 1, ε = 0 and w₁₂ = 2, w₁₃ = 3,
w₂₃ = 5, w₃₂ = 7. On (0,4) the slopes are +10 before 2 and −8 after 2.
The earlier segment has the extra +6 from H₀.

A group moves several finite infections by the same δ with unit Jacobian.
Use the infection formula above for sources and recipients outside the
group. For two group members j and k with Iⱼ < Iₖ, the only exposure term
is −wⱼₖ [min(Rⱼ, Iₖ + δ) − (Iⱼ + δ)]. Its slope changes from zero to
+wⱼₖ at Rⱼ − Iₖ. The internal gap stays fixed. This avoids subtracting
large opposing rates. Combine all interior knots, integrate the log density
along each linear segment and select a segment by mass. With log heights f
and g, width h and slope s, its log mass is

    max(f,g) + log(−expm1(−|s|h)) − log |s|,  or  f + log h when s = 0.

An inverse exponential CDF measured from the higher endpoint gives the
within-segment draw. Small terms in slopes and relative log masses are
retained by compensated summation.

Each coordinate intersects its observation bounds with the parent and
child constraints. A removal must follow detection and all transmissions
from that person. For a group, ignore only infection-order constraints
internal to the group. Even an internal parent's removal stays fixed.
A zero-width interval stays at its current value. Groups use the fixed
parent graph and rates, independent of time gaps. Individual coordinate
updates still move those gaps.

The derivation holds in real arithmetic. A floating-point addition can
round different members of a group in different directions. Recover the
rounding error for each addition with TwoSum. A shared component of that
error just changes the offset. Let Δ be the range of the errors. Relative
to a common translation, the length of each affected exposure interval
can then change by at most Δ. Multiplying Δ by the sum of incident hazards
and both endpoint totals bounds the change in integrated hazard. Leave the
group untouched if this exceeds `sqrt(eps(Float64))` in log density, if
an internal gap changes materially or if a constraint is violated.
Very large rates or dates with little floating-point precision can therefore
reduce movement. This safeguard limits numerical error. It cannot represent
the continuous conditional exactly on a floating-point grid.

## Restricting the proposed travel

The infection update can condition on one extra random interval when
the sequence likelihood makes large changes unlikely. Write x for the
chosen infection date, or one group's common coordinate at fixed offsets.
For a fixed width W, draw an anchor a uniformly on [x − W, x]. Intersect the
feasible line with [a, a + W] and use the same piecewise exponential sampler.
The joint density of x and a given the other coordinates is proportional to

    π(x) 1(a ≤ x ≤ a + W) / W.

Integrating a gives the original epidemic conditional π. Given a, the
normalizer for the truncated line is identical for both directions. Thus
redrawing the anchor and then the coordinate gives a reversible marginal
kernel for x. Simply centering a fixed interval on the current value would
lose this cancellation. The default infinite width uses the whole legal
line with no anchor. Removal updates always use the full conditional.

## PhyloILM and saved scores

A Gibbs coordinate or group move is reversible for the conditional epidemic
density. In a uniformly shuffled batch every composition of these moves
has the same probability as its reverse. Therefore only the sequence
likelihood ratio remains in a Metropolis correction for that batch.
A fixed one-way order need not have this property. Rejected batches discard
their private event copy. Removal updates can reuse the sequence score
only if the first finite date used by the tree is unchanged.

Finally one replay refreshes the accepted marginal epidemic score and
individual parent probabilities. The next parent move and conditional
parameter evaluation use that state. Tests check segment slopes against
fresh replay across reordered asymmetric examples, the hand-computed
distribution above, endpoint cases and complete saved joint scores.

The separate common offset for TN-ILMs translates **all** finite dates.
It keeps all rate fractions, parent probabilities, durations and time gaps
fixed, including with a network prior. The feasible offset is uniform over
the intersection of absolute observation windows. Fixed sequence sampling
dates prevent using this shortcut for PhyloILMs.
For this common translation, the SIR sampler can bound the rounding effect
using the sum of all possible rates. The general batched update compares
the shifted replay to the current marginal score and discards translations
whose score changed by more than the same absolute tolerance.

## Reversing a pair in TN-ILM

The identity of a retained parent fixes the order of two infections. Even
when both dates move together, changing that order can require several
unlikely intermediate source assignments. With finite `swap_rate`, end the
time block by choosing one unordered pair uniformly among acquired cases
whose reporting windows overlap and whose transmission rates reach the
threshold in both directions. The allowed list depends on risk, observed
reports and event presence. It is independent of the parents and latent
order. Reject an exchange that violates either observation window or a
removal bound. There is no retry until success.

The exchange permutes two dates, has unit absolute Jacobian and is its own
inverse. At this stage the current date vector has the correct marginal
distribution if the incoming joint state was stationary. The Metropolis
ratio is the ratio of the two marginal epidemic likelihoods at fixed risk
parameters. Replay includes all jump terms and inter-event hazards, even
for unrelated people. Immediately draw **all** parents at the resulting
dates on either outcome, before recording the draw or updating any other
block. This restores the joint distribution. An old parent can have zero
probability at the exchanged dates. The argument fails for PhyloILM because
its sequence factor depends on the parents.

## Reversing one parent and child together

The second option, `reversals`, works on the **joint** epidemic and source
distribution. Suppose H infected P at time a and P infected C at b > a.
H can also denote an outside introduction. Require both a and b to be in
both reporting windows, with both samples after b. Exclude tied infection
times at either end. Replace those two events by H infecting C at a and C
infecting P at b. Transfer the children infected by P between a and b to C.
After b, P and C each retain their own children. Keep removal times fixed.

This is an involution. Select C uniformly from all finite infections, including
those with an ineligible parent, and reject unsupported attempts. The inverse
selects P with the same probability. A permutation of dates has unit absolute
Jacobian. Only the selected jump rates of the two endpoints and the
transferred children change. In the survival integral, only the interval
(a,b) changes. Write `w[i,j]` for the rate from i to j. The old minus new
integrated hazard is

```
(b-a) × (γ[P] - γ[C] + ε[C] - ε[P] + w[P,C] - w[C,P])
  + sum over k outside {P,C} of
       susceptible_time(k,a,b) × (w[P,k] - w[C,k])
     + infectious_time(k,a,b)  × (w[k,C] - w[k,P]).
```

Add the log ratios of the changed jump rates to obtain the log acceptance
ratio. The first-event denominator and both endpoint times are unchanged.
Once the rates are available this costs one pass over the population.
The final replay restores the complete marginal score and source probabilities.

From a to b, C takes over exactly the part of the lineage previously carried
by P. The fork at b still leads to the same two labelled samples. This
can change the inferred infector without moving a branch date. For extra
protection the PhyloILM implementation checks the sequence likelihood once
after any accepted reversals. The same random-scan Metropolis kernel applied
a fixed number of times is reversible for the joint epidemic distribution,
so only the sequence ratio is needed in this last decision. A reversal by
itself leaves the mean infection time unchanged. Examine individual dates,
order indicators and source probabilities as well.

## Reassigning several children at fixed dates in PhyloILM

Narrow observation windows can rule out reversals. Two sources may still
compete to explain several recipients. A single change can produce a tree
with low sequence likelihood while changing both sources together is
plausible. `ParentMove(exchanges=16)` tries 16 such updates following its
ordinary single-recipient proposals. The default number of exchanges is zero.

Choose an acquired case k uniformly. If k has an internal source j, list
the direct children of j or k that have strictly positive source weights
from **both** people. Exclude j and k. With fewer than two candidates,
stay put. Otherwise, with equal probability choose either the whole group
or a uniformly selected pair within it. Replace j by k and k by j for
each chosen child. A pair may start with the same source.

The edge j → k stays fixed. Each child still has one of these two parents,
and dates, rates and any network prior are unchanged. Thus both directions
choose k and the affected subset with identical probabilities. Restricting
the initial draw to eligible edges could break this symmetry. The log
acceptance ratio is the change in sequence log likelihood plus the change
in **all** affected conditional parent log probabilities. Each accepted
move replaces the complete source terms and sequence score before the next
proposal. The epidemic replay still describes the same rates and dates.
