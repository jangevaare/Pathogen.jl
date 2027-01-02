# Glossary

These definitions describe how the words are used in this guide.
Use the [Julia reference](api.md) for function arguments.

## People, time and disease

| Term | Meaning |
|:--|:--|
| Acquisition | The start of an infection. A person can acquire infection before becoming infectious. |
| Bystander | Someone at risk whose time without infection still informs the rates. |
| Case | A person or episode that meets the study's case definition. A reported case and a true infection can differ. |
| Cohort | A group defined by a shared criterion, such as acquiring infection in a particular week. |
| Competing risks | Several events can end a period at risk. For instance, a discharge ends the chance of dying during that hospital stay. |
| Covariate | A measured feature used to explain variation, such as a shared household or distance between individuals. |
| Cumulative incidence | Probability that a particular event has happened by a specified time among those at risk at the start. [Other exits can prevent it](endpoints.md). |
| Entry episode | An infection already present at the start of follow-up. It has no acquisition date inside the study. |
| Event | A transition that actually happened, with a person, time and identity. |
| Exposure | Contact with a possible source. In an SEIR graph the change S → E denotes acquisition. Exposure to a source alone need not produce infection. |
| External pressure | A contribution to the hazard from outside the modelled roster, also called a spark. The fitted term may have several explanations. |
| Generation interval | Time from a source's acquisition to a recipient's acquisition. A serial interval instead uses the two symptom onset times. |
| Hazard or rate | Chance per unit time of an event in the limit of a very short interval, given current conditions. A rate can exceed one. |
| History or trajectory | Initial states and a time-ordered record of changes. A trajectory often refers to one person's path. |
| Incidence | New events over an interval. A count, a proportion and a rate per person-time have different denominators. Check the reported units. |
| Incubation period | Time between acquisition and symptom onset. |
| Latent period | Time between acquisition and becoming infectious. In statistics a latent quantity can mean any unobserved quantity. |
| Person-time | Time contributed by each person, added across people. Ten people followed for two days provide 20 person-days. |
| Prevalence | Fraction or number of people in a specified state at a given time. State whether you mean infected, infectious or symptomatic. |
| Removal | Leaving the infectious state, which could represent recovery, isolation or death, depending on the model. |
| Reproduction number | Expected onward infections under specified conditions. ``R_0`` refers to the start in a susceptible population. ``R_t`` reflects transmission conditions at time ``t``. A realized cohort count answers a different question. |
| Roster | All study members whose histories the model represents, including those without observations. |
| State | A label for a person's current condition. S, E, I and R usually denote susceptible, exposed, infectious and removed. |
| Structural zero | A rate ruled out for every possible history and parameter value. |
| Transition | An allowed change of state. An absorbing state has none leaving it. |
| Waning | Loss of protection, such as a return from recovered to susceptible. |

See [states and histories](histories.md) and [reproduction over time](reproduction.md).

## Surveillance and sources

| Term | Meaning |
|:--|:--|
| Ascertainment | The process by which an episode becomes known to the study. A reporting attempt may still fall outside observation. |
| Censoring | Knowing that an event is later than a cutoff, earlier than a date or within an interval, without knowing its exact time. |
| Conditional independence | Given stated information, learning one result gives no additional information about the other. |
| Coverage | The people and times for which the study could have detected or recorded something. |
| Genealogy | A dated tree connecting genetic samples through shared ancestry. A transmission tree connects infection episodes. |
| Ignorable absence | Under the stated model, knowing a visit was missed gives no extra information about the disease path given the model inputs. |
| Imported case | Someone classified as having acquired infection outside the area or population of interest. This classification depends on the study definition and the evidence available. |
| Individual-level model (ILM) | A model with a state and risk for each person. In Julia, `ILM` fits histories and rates using total risk. When contributions are known and no extra evidence depends on the links, it can sum over the sources. |
| Transmission network individual-level model (TNILM) | Retains one source or outside origin for each acquisition in a draw. |
| Odds ratio | One group's odds divided by another's. Odds are the probability of an event divided by the probability of its absence. See the [voyage example](voyages.md). |
| Outside source or spark | A contribution to the acquisition rate from beyond the modelled roster. A missing contact within the study area can look like a spark. Calling it an import requires an additional assumption. |
| Pin | An event required to occur at an exact time. A wider window allows the time to vary. |
| Parent | The infection episode that caused a particular acquisition. A possible influence need not be a realized parent. |
| PhyloILM | A model that retains transmission links and uses dated genetic samples as evidence about ancestry. |
| Renewal model | A model in which earlier infections contribute to current incidence according to how long ago they occurred. |
| Selection | How people, observations or entire outbreaks enter the analysis. A threshold based on reports can change a comparison between groups. |
| Sensitivity | Probability of testing positive when in a state the test targets. |
| Specificity | Probability of testing negative when outside those states. |
| Substitution model | A probability model for changes in a sequence over time. A clock links the evolutionary distance to elapsed time. |
| Truncation | Restriction to a subset of possible values. A truncated probability distribution is normalized over the retained set. |

See [surveillance](surveillance.md) and [genes and ancestry](genetics.md).

## Inference and computation

| Term | Meaning |
|:--|:--|
| Adaptation | Using earlier draws to adjust how new values are proposed. Here we usually stop adaptation before collecting draws for analysis. |
| Batch | A group of dates proposed together, or a group of consecutive draws used to estimate Monte Carlo error. |
| Burn-in | Saved rows deliberately excluded at the beginning. With all sweeps saved, `burnin=b+1` drops initialization and `b` warmup sweeps. |
| Chain | A sequence of related draws. Independent chains use different random streams and can start from different histories. |
| Conditional distribution | The distribution of one quantity given specific values of others. |
| Credible interval | A range with a stated posterior probability given the data, model and prior. |
| Density | Probability per unit of a continuous quantity. Integrate it over an interval to obtain a probability. |
| Draw | One sampled set of values, possibly including a complete history, rates and transmission links. |
| Effective sample size (ESS) | Roughly the number of independent draws with comparable precision for a particular calculation in a chain. For weighted particles it describes concentration of weight. |
| Estimator | How you turn the sampled information into an answer. You could count sampled links or average their conditional probabilities. |
| Gibbs update | A draw from the conditional distribution of a variable given the variables held fixed. |
| Hypergeometric distribution | Probabilities for how many labels of a given kind appear when drawing a fixed number without replacement. See the [admissions example](endpoints.md). |
| Identifiability | Whether the observable data can distinguish different underlying parameter values or explanations. |
| Likelihood | Probability or density of data for a proposed set of unknowns, viewed as a function of those unknowns. |
| Marginalize | Sum or integrate over an unknown quantity, weighting the possibilities according to the model. |
| MCMC | Markov chain Monte Carlo, a way to sample from a distribution using a sequence of related draws. |
| Metropolis–Hastings | A proposal and an acceptance rule that account for the target and how likely the forward and reverse moves are. |
| Mixing | How readily a chain explores the different possibilities supported by the model and data. |
| Monte Carlo standard error (MCSE) | Estimated uncertainty in a numerical summary due to finite sampling time. |
| Particle | A possible history with its links and parameters. Its weight gives its share of the estimate in [sequential Monte Carlo](annealing.md). |
| Pilot | A short preliminary comparison used to make decisions about a longer analysis. |
| Posterior | Distribution of the unknowns after combining the likelihood and prior. |
| Prior | Distribution describing uncertainty before using these data. |
| Proposal | A candidate change to the current draw. A rejected proposal can cause the previous value to be recorded again. |
| R̂ | A diagnostic comparing variation within and between chains. It is unrelated to an epidemic reproduction number. |
| Schedule | The chosen set of sampling moves in order. A sweep applies this schedule once. |
| Sequential Monte Carlo (SMC) | Represent a sequence of distributions with weighted particles. Resampling makes copies of some particles and drops others. |
| Stationarity | If the current draw has a particular distribution, applying the update leaves the next draw with that same distribution. See the [two-case check](reconstruction.md). |
| Support | The set of possible values under the model, data and constraints. |
| Target | The distribution the sampler is meant to preserve. |
| Warmup | Initial sampling used to move away from starting values and possibly tune proposals. |

See [how the updates work](sampling.md) and [checking the results](diagnostics.md).
