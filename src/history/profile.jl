# A profile belongs to an accepted history, never a proposed history.
# Delay the update until a parameter move needs it. This makes several
# accepted date or path changes between parameter moves a single edit.
struct _RateProfile{M,S,B,R,P}
  model::M
  basis::S
  models::B
  reverse::R
  history::History
  statistics::_RateStatistics
  plan::P
  edits::Int
end

_has_formula(r) = r isa RateFormula
_has_formula(r::SourceRates) = _has_formula(r.external) || _has_formula(r.pair)
_has_formula(r::FactorizedRates) = _has_formula(r.recipient) || _has_formula(r.source)
# Fall back to ordinary replay before treating a converted, rounded
# input as zero. Its transition might never be reached on this path.
_positive_inputs(keys,p) = all(k -> 0.0 < Float64(getproperty(p,k)) < Inf, keys)

function _same_coefficients(fixed,p)
  q = _project_rate(p,keys(fixed))
  return typeof(q) === typeof(fixed) && isequal(q,fixed)
end

function _patch_statistics(profile, h, p)
  current = profile.history
  if profile.edits >= 255 || current.ties !== :reject || h.ties !== :reject ||
     !_same_scoring_window(profile.model, current, h)
    return nothing
  end
  d = profile.statistics
  updated = _RateStatistics(length(d.exposure),length(h.events))
  edited = BitSet()
  for b in eachindex(d.exposure)
    before = d.exposure[b]
    _wide_replay(before) && return nothing
    record = (old=view(d.hazard,b,:), new=view(updated.hazard,b,:))
    change = _edit_delta(profile.models[b], p, current, h, profile.reverse, edited, record)
    # The edit kernel returns old exposure minus new exposure.
    after = before - change
    if !isfinite(after) || after < 0 || _cancellation(before, after)
      return nothing
    end
    updated.exposure[b] = after
    updated.first[b] = d.first[b]
    updated.backends[b] = :patch
  end
  return updated
end

# Bound the extra event tables for automatic parameter updates. Allow
# room for old and new hazards, the mixed rows and construction scratch.
function _profile_capacity(basis)
  bytes_per_event = 128 + 6*sizeof(Float64)*length(basis.powers)
  return div(64*1024^2,bytes_per_event)
end
_profile_fits(basis, nevents) = nevents <= _profile_capacity(basis)

function _build_profile(old, m, h, p, q=nothing)
  reuse = old isa _RateProfile && old.model === m
  spec = reuse ? old.basis : _rate_basis(m)
  spec === nothing && return nothing
  # Coefficients are independent of the formula variables. A supported
  # initial state can put one of them exactly at zero. Evaluating the
  # log profile itself still requires an interior parameter vector.
  all(k -> 0.0 <= getproperty(p,k) < Inf,spec.variables) || return nothing
  fixed = _project_rate(p,spec.inputs)
  isbits(fixed) || return nothing
  _profile_fits(spec,length(h.events)) || return nothing
  if q !== nothing
    _same_coefficients(fixed,q) && _positive_inputs(spec.variables,q) || return nothing
  end
  if reuse
    models, reverse = old.models, old.reverse
  else
    models = [_basis_model(m,row) for row in spec.powers]
    # The original candidate support contains every monomial's support.
    # Keep one reverse index even when many terms share the same pairs.
    reverse = (reverse=map(r -> _reverse_support(r,length(m.initial)), values(m.rates)),)
  end
  d = nothing
  edits = 0
  if reuse && _same_coefficients(old.plan.fixed,p)
    old.history === h && return old
    d = _patch_statistics(old,h,p)
    d === nothing || (edits = old.edits+1)
  end
  d === nothing && (d = _prepare_statistics(models,h,p))
  plan = _compile_rates(m,h,spec,fixed,d,nothing)
  return _RateProfile(m,spec,models,reverse,h,d,plan,edits)
end

function _rate_profile(work, m, draw, q=nothing)
  any(_has_formula, values(m.rates)) || return nothing
  profile = _build_profile(work.profile, m, draw.history, draw.parameters, q)
  profile === nothing || (work.profile = profile)
  return profile
end

function _reuse_candidate(work, problem, draw, q)
  m, h = problem.model, draw.history
  any(_has_formula,values(m.rates)) || return _candidate(work,problem,h,q)
  prior = _parameter_prior(q,problem.priors)
  isfinite(prior) || return nothing
  # Reuse only when changing formula variables or unrelated parameters.
  # An arbitrary proposal for a kernel parameter must not replace the
  # accepted cache. If accepted it will be recognized on the next call.
  try
    profile = _rate_profile(work,m,draw,q)
    if profile !== nothing
      ll = profile.plan(q)
      if isfinite(ll) && !_wide_replay(ll)
        obs = problem.law === nothing ? 0.0 :
              observation_loglikelihood(h,problem.law,problem.data,q)
        score = HistoryScore(ll,0,obs,prior,0)
        return _supported(problem,h,q,score) ? score : nothing
      end
    end
  catch err
    err isa _UnstableRates || rethrow()
  end
  return _candidate(work,problem,h,q)
end
