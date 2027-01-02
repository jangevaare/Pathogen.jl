# Where the samplers came from

A case report tells us when someone came to attention. A sequence tells
us something about the ancestry of the sample. Neither records a complete
chain of infections. Two research communities developed ways of filling
in these gaps.

This page traces **early documented uses**. There are several dates worth
distinguishing for each idea. A paper may derive a probability, a later paper
may show how to sample it efficiently, and a package may implement a modified
version. The examples below establish that a method was in use by a given
date. They seldom establish priority for the exact Pathogen implementation.

```@contents
Pages = ["sampler-history.md"]
Depth = 2
```

## From one reconstruction to many

An **epidemic history** records who changed state and when. A **genealogy**
records how sampled lineages share ancestors. Many histories or trees can
explain the same observations. Markov chain Monte Carlo (MCMC) visits a
succession of possibilities, spending more time in regions with more
posterior probability. The posterior is the probability distribution after
combining the observations with the model and prior information.

- [Wild, Commenges and Etcheverry (1993)](https://doi.org/10.2307/2348474)
  used MCMC to work back from AIDS diagnoses to the number of new HIV
  infections in earlier periods. These unknowns were counts. For an example
  using individual locations, Gibson described fitting a model to plant
  disease maps in [March 1996](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/78A624DA45475056ABD9414E2DD4D752/S0021859600077455a.pdf/div-class-title-proceedings-of-the-twenty-eighth-meeting-of-the-agricultural-research-modellers-group-div.pdf#page=3).
  The [full paper](https://doi.org/10.1111/1467-9876.00061) appeared in 1997. [Gibson and Renshaw (1998)](https://doi.org/10.1093/imammb/15.1.19) and [O’Neill and Roberts (1999)](https://doi.org/10.1111/1467-985X.00125)
  studied models in which part of the infection process is hidden.
- In evolutionary inference, [Kuhner, Yamato and Felsenstein (1995)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1206705/)
  sampled genealogies to estimate a likelihood. [Larget and Simon (1999)](https://pages.stat.wisc.edu/~larget/phylogeny/larget-simon-MBE-1999.pdf)
  trace Bayesian MCMC on trees back to two 1996 dissertations, by Mau and
  [Li](https://etd.ohiolink.edu/acprod/odb_etd/etd/r/1501/10?clear=10&p10_accession_num=osu1487942182323916).
  [Mau and Newton (1997)](https://www.cs.princeton.edu/courses/archive/spr06/cos598C/papers/MauNewton1997.pdf)
  and [Yang and Rannala (1997)](https://doi.org/10.1093/oxfordjournals.molbev.a025811) are early published examples.
- [Pybus and colleagues (2001)](https://pubmed.ncbi.nlm.nih.gov/11423661/)
  estimated the basic reproduction number of hepatitis C from viral
  sequences. [Drummond and colleagues (2002)](https://doi.org/10.1093/genetics/161.3.1307)
  estimated a dated genealogy and evolutionary parameters together using
  samples taken at different dates. [Volz and colleagues (2009)](https://doi.org/10.1534/genetics.109.106021)
  used the timing of shared ancestry to estimate epidemic parameters.
  [Grenfell and colleagues (2004)](https://pubmed.ncbi.nlm.nih.gov/14726583/)
  called the study of these links between epidemiology and evolution
  **phylodynamics**. Identifying individual transmission routes is a further step.
- Today, [EpiILMCT](https://cran.r-project.org/web/packages/EpiILMCT/refman/EpiILMCT.html#epictmcmc) offers epidemic inference with missing dates, and
  [BEAST 2](https://www.beast2.org/xml/beast.base.evolution.operator.Exchange.html) provides operators that propose changes to trees.

**Where did the individual-level models come from?**
[Deardon and colleagues (2010)](https://www3.stat.sinica.edu.tw/statistica/j20n1/J20N18/J20N18.html)
modelled individual infection risks in discrete time.
[Angevaare, Feng and Deardon (2021)](https://doi.org/10.1016/j.sste.2021.100410)
introduced continuous-time transmission network ILMs. Each possible
source competes to cause the next acquisition. Their
[software paper (2022)](https://doi.org/10.18637/jss.v104.i04) describes
the original Pathogen.jl sampler. Today a retained link identifies
which episode of the source infected which episode of the recipient.

**When did genetic evidence enter Pathogen?** Angevaare, Feng and
Deardon presented phylodynamic individual-level models at
[the 2016 Joint Statistical Meetings](https://ww2.amstat.org/meetings/jsm/2016/onlineprogram/AbstractDetails.cfm?abstractid=321352).
[Angevaare's dissertation (2020, section 4.2.3)](https://atrium.lib.uoguelph.ca/bitstreams/1eea9740-d190-4dc9-9570-04d9a4f286c4/download#page=98)
describes how to score sampled sequences on a tree constructed from the
transmission history. The current [genetic guide](genetics.md) covers
repeated episodes and multiple samples from one person.

The general machinery is older. A **Metropolis–Hastings** step proposes
a change and can reject it. The acceptance rule accounts for the target
density and how readily the reverse change could be proposed.
[Metropolis and colleagues (1953)](https://people.umass.edu/bvs/The_1953_paper.pdf) considered symmetric proposals.
[Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) described the general ratio. A **Gibbs** step draws
from a conditional distribution, holding specified other quantities fixed.
[Geman and Geman (1984)](https://doi.org/10.1109/TPAMI.1984.4767596)
used conditional sampling in image restoration. [Tanner and Wong (1987)](https://doi.org/10.1080/01621459.1987.10478458)
developed **data augmentation**, alternating between filling in missing
values and updating model parameters. See [Gelfand and Smith (1990)](https://doi.org/10.1080/01621459.1990.10476213) for the connection with statistical inference.

## One uncertain date

If a child could have been infected between two school visits, keep the
other dates fixed and ask where in that interval the infection could fall.

[O’Neill and Roberts (1999, section 3)](https://doi.org/10.1111/1467-985X.00125) drew the first infection time
from a shifted exponential conditional distribution. They used
Metropolis–Hastings for later infections. [Bu and colleagues
(proposition 4.2, preprint 2019)](https://arxiv.org/pdf/1910.04221v1#page=17) obtained truncated exponential draws for
a block of missing recoveries under specific contact assumptions.

Changing an internal node time is a related question in phylogenetics.
[Mau and Newton (1997)](https://www.cs.princeton.edu/courses/archive/spr06/cos598C/papers/MauNewton1997.pdf) moved node heights. The
[BEAST 2 Uniform operator](https://www.beast2.org/xml/beast.base.evolution.operator.Uniform.html) proposes a height between neighbouring nodes.
A uniform proposal on an allowed interval only gives an exact conditional
draw if the conditional density is flat there.

In Pathogen, `ShiftEventTime` makes a local proposal. `EventTimeGibbs`
can integrate the probability of each possible ordering and draw a time
within it. The [move guide](operators.md) explains when a correction is
necessary. `SIRTimeGibbs` combines several operations for a fixed set
of cases under its own assumptions.

## A whole path, including no episode

A negative test on Friday can follow a brief episode earlier in the week.
To explore this possibility the number of events must be able to change.

[O’Neill and Roberts (1999)](https://doi.org/10.1111/1467-985X.00125)
already proposed adding or deleting individual infection events.
[Fintzi and colleagues (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6275108/) proposed whole individual histories
using discrete observations and corrected for the epidemic process.
Their [BDAepimodel code](https://github.com/fintzij/BDAepimodel) illustrates the approach. Pathogen's
`ResamplePath` uses the changing exposure from other people to propose
a path. Its acceptance step also considers the observations and what
happened to everyone else.

**Uniformization**, dating back to [Jensen (1953)](https://doi.org/10.1080/03461238.1953.10419459),
introduces extra candidate times at which the state may
stay unchanged. This lets a sampler use a finite random set of times while
targeting a continuous-time model. [El-Hay, Friedman and Kupferman
(2008)](https://proceedings.mlr.press/r6/el-hay08a.html) studied one component of an interacting system at a time.
[Rao and Teh (2011)](https://proceedings.mlr.press/r9/rao11a.html)
introduced a sampler using virtual jumps and forward and backward passes.
Their [2013 article](https://www.jmlr.org/papers/v14/rao13a.html)
gives the derivation and applications. [Choi and Rempala (2012)](https://doi.org/10.1093/biostatistics/kxr019) used
uniformization for aggregate epidemic processes.

On an evolutionary tree, a **substitution map** describes the changes
along each branch. [Nielsen (2002)](https://doi.org/10.1080/10635150290102393) sampled character histories.
[Rodrigue and colleagues (2008)](https://doi.org/10.1093/bioinformatics/btm532) used uniformization and
[Irvahn and Minin (2014)](https://doi.org/10.1089/cmb.2014.0062) used virtual jumps in [phylomap](https://github.com/vnminin/phylomap).
[phytools](https://cran.r-project.org/web/packages/phytools/refman/phytools.html#make.simmap) also provides stochastic character mapping.

Pathogen's [`ConditionalPath`](trajectories.md) uses the test results,
the focal person's exposure, and the rest of the outbreak. A person who
remained susceptible contributes information about how long others could
have been infectious.

## Who infected whom?

A **transmission parent** is the source of a particular infection episode.
A genetic ancestor may lie in an unsampled host or within the same host
as its descendant. Read the meaning of an edge before comparing packages.

[Britton and O’Neill (2002)](https://staff.math.su.se/tom.britton/papers/J14.pdf#page=7) drew uniformly among eligible neighbours
when their rates were equal. [Kenah, Lipsitch and Robins
(2008, equation 5)](https://arxiv.org/pdf/0706.2024#page=12)
gave the relative hazard formula including outside infection.
[Wallinga and Teunis (2004)](https://doi.org/10.1093/aje/kwh255) used relative weights based on the time
between symptom onsets. Their approach is available in
[EpiEstim](https://cran.r-project.org/web/packages/EpiEstim/refman/EpiEstim.html#wallinga_teunis). A time-based weight and a pair-specific hazard can give
different answers.

[Cottam and colleagues (2008)](https://doi.org/10.1098/rspb.2007.1442)
used a consensus phylogeny to score possible transmission trees.
[Morelli and colleagues (2012)](https://doi.org/10.1371/journal.pcbi.1002768)
used an approximation based on genetic distances.
[Ypma and colleagues (2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3813836/)
sampled transmission trees together with compatible phylogenies.
[Didelot, Gardy and Colijn (2014)](https://doi.org/10.1093/molbev/msu121)
assigned parts of a dated genealogy to hosts. The R package
[TransPhylo](https://github.com/xavierdidelot/TransPhylo) takes a dated
tree as input to `inferTTree`. In
[outbreaker](https://doi.org/10.1371/journal.pcbi.1003457) and
[outbreaker2](https://cran.r-project.org/web/packages/outbreaker2/refman/outbreaker2.html), an ancestor can be separated from a sampled case by
unobserved generations, depending on the settings.

Use `source_probabilities` to average over eligible sources in compatible
fits. `ResampleSources` updates retained links. `WithSources` can introduce
parents temporarily to move related dates. The order of steps matters.
[Van Dyk and Park (2008)](https://doi.org/10.1198/016214508000000409)
describe **partial collapse**, integrating out a variable in some
updates. [Van Dyk and Jiao (2015)](https://doi.org/10.1080/10618600.2014.930041)
show why a later Metropolis–Hastings update can be invalid if it uses
the old value. A TNILM step that changes dates with links integrated out
restores compatible links before returning. A genetic fit must account
for how changing links alters the sequence likelihood.

One way to reduce the cost of checking possible parents is to keep
the current choice and draw a few new candidates.
[Tjelmeland (2004)](https://www.math.ntnu.no/preprint/statistics/2004/S4-2004.pdf)
studied using multiple proposals.
[Cardoso and colleagues (2022), Section 2.1](https://proceedings.neurips.cc/paper_files/paper/2022/file/04bd683d5428d91c5fbb5a7d2c27064d-Paper-Conference.pdf)
describe the Gibbs calculation for iterated sampling–importance–resampling.
In Pathogen we use this calculation for [one source](transmission-pilots.md)
and for [two sources together](annealing.md). A proposal for two
recipients can specifically try a common infectious episode. We also
use the same candidates to compare two weights on the sequence evidence.

## Travel together or exchange places

When the data support a short transmission interval, it can be difficult
to move either date alone. Two different questions arise. Could the
whole pair have been infected earlier? Could the second person actually
have been first?

In 1998, [Thorne, Kishino and Painter](https://doi.org/10.1093/oxfordjournals.molbev.a025892)
scaled node times and changed evolutionary rates in the opposite direction.
The shared idea is to move quantities that compensate for one another.
[RevBayes](https://revbayes.github.io/documentation/mvUpDownScale.html) implements a related up-down scale proposal.

The [example with two introductions](introductions.md) uses a related
idea. The proposed transmission links bring two lineages together
more recently. A faster genetic clock can help explain the same
sequence differences in the shorter time. Try adjusting the clock by
too much. The example shows why this can also reduce acceptance.

In an epidemic model, [Britton and O’Neill (2002)](https://staff.math.su.se/tom.britton/papers/J14.pdf#page=7) held
the latest infection fixed while rescaling other dates and two rates.
A separate move exchanged the infection dates of the first case and one
of its children.
[Groendyke, Welch and Hunter (2011)](https://www.cs.auckland.ac.nz/~davidw/davidw_files/groendyke%202011%20Bayesian%20Inference%20for%20Contact%20Networks%20Given%20Epidemic%20Data.pdf#page=8)
exchanged exposed and infectious entry dates when changing the first
case. In [phybreak (2017, Figure 5F)](https://doi.org/10.1371/journal.pcbi.1005495.g005)
a later case can switch dates and positions with the first person they
infected. [BadTrIP (2018, proposal 4)](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1006117)
allowed an internal parent to exchange roles with its first recipient.

`LinkedShift` translates a group while preserving its internal gaps.
`PairTimeMove(:gap)` changes a signed gap around a fixed midpoint.
`ReverseTransmission` exchanges the order and reverses an edge.
In [outbreaker2](https://cran.r-project.org/web/packages/outbreaker2/refman/outbreaker2.html),
`swap_cases` exchanges a source and a recipient. Pathogen's
`SwapPaths` exchanges entire histories of people with the same initial
state. Observations and covariates stay with each person. These operations can fail for different reasons, including a
latent period that leaves an existing child without an infectious parent.

## Detach a group and try another parent

[Wilson and Balding (1998)](https://doi.org/10.1093/genetics/150.1.499)
described detaching and reattaching part of a dated genealogy.
[BEAST 2](https://www.beast2.org/xml/beast.base.evolution.operator.WilsonBalding.html) documents a related branch proposal.
[Hall, Woolhouse and Rambaut (2015)](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1004613) changed the transmission tree
through a genealogy partitioned by host. The
[BEASTLIER repository](https://github.com/mdhall272/beastlier)
describes the BEAST 1 workflow and work towards a BEAST 2 package.
Montazeri and colleagues described pruning and regrafting directly on
a transmission tree in a [2018 preprint, move 1](https://arxiv.org/pdf/1801.07660#page=7)
and a [2020 paper](https://doi.org/10.1515/sagmb-2019-0026).

`SubtreeMove` changes the incoming source of a group of connected
episodes. It can also change dates. Descendants in a transmission tree
need not form one exclusive group on the [genealogy](genetics.md).

## Exchange complete histories

[MrBayes in 2001](https://doi.org/10.1093/bioinformatics/17.8.754)
described Metropolis-coupled Markov chains for phylogenetic trees,
crediting Geyer’s 1991 work on coupled sampling. Chains with different
weights on evidence occasionally exchange states. For an infectious
disease application, a [2014 analysis of influenza A/H3N2](https://doi.org/10.1186/s12862-014-0272-2)
used coupled sampling for migration parameters and trees. Its questions
concerned movement of viral lineages between regions. It did not
estimate individual infection episodes.

[Müller and Bouckaert (2020)](https://doi.org/10.7717/peerj.9473)
describe adaptive coupling in BEAST 2, including the difficulty of
assessing convergence from a rapidly changing cold chain. Pathogen's
[genetic tempering](tempering.md) changes the weight on sequence data
alone. Its optional pilot chooses intermediate weights on separate
chains before the analysis.

[Syed and colleagues (2021)](https://proceedings.mlr.press/v139/syed21a.html)
used symmetric Kullback–Leibler divergence to help design the path
between distributions, including situations where almost every proposed
exchange fails. Pathogen keeps the path fixed and uses a related
distance to choose intermediate powers when a pilot finds a gap with
no successful exchanges.

## Add information to weighted histories

[Del Moral, Doucet and Jasra (2006)](https://www.stats.ox.ac.uk/~doucet/delmoral_doucet_jasra_sequentialmontecarlosamplersJRSSB.pdf)
gave a general method for using a population of weighted draws to
explore a sequence of distributions. [Zhou, Johansen and Aston (2016)](https://doi.org/10.1080/10618600.2015.1060885)
used a conditional effective sample size to decide how far to advance.

In phylogenetics, [Wang, Wang and Bouchard-Côté (online 2019)](https://doi.org/10.1093/sysbio/syz028)
increased the influence of sequence data gradually. Their
[annealedSMC software](https://github.com/liangliangwangsfu/annealedSMC)
explores phylogenetic trees. For epidemic monitoring,
[Birrell and colleagues (2020)](https://doi.org/10.1214/19-AOAS1278)
gradually added new observations to an age-structured model of influenza.
Pathogen's [weighted histories](annealing.md) represent a whole outbreak
on a known roster. Each includes individual dates and sources. The
sequence likelihood alone increases in weight.

## Learn the rates

An epidemic model with known dates can reduce a rate update to two
numbers, a count and an amount of exposure. A **conjugate prior** gives
a posterior in the same family. [O’Neill and Roberts (1999)](https://doi.org/10.1111/1467-985X.00125) and
[Clancy and O’Neill (2008)](https://projecteuclid.org/journals/bayesian-analysis/volume-3/issue-4/Bayesian-estimation-of-the-basic-reproduction-number-in-stochastic-epidemic/10.1214/08-BA328.pdf) derived Gamma updates in epidemic models.
[Lartillot (2006)](https://doi.org/10.1089/cmb.2006.13.1701) used
conjugate updates with augmented substitution histories. [NIMBLE](https://r-nimble.org/manual/cha-mcmc.html)
recognizes several such relationships automatically.

A useful classical result concerns two independent Gamma rates with
a common scale. Their sum and the fraction contributed by the first
rate are independent. See [Lukacs (1955)](https://doi.org/10.1214/aoms/1177728549).
When either rate could explain an infection, each observed jump also
weights the possible fractions. In Pathogen, [`RateGibbs`](computation.md)
can draw one rate or two competing rates together. `RateScale` only
changes their common scale. A second update has to change their ratios.

**Slice sampling** first draws a height under a density curve and then
moves within the region above it. See [Neal (2003)](https://arxiv.org/abs/physics/0009028) for the method,
[Phycas (2010)](https://phylo.bio.ku.edu/phycas/manual.pdf#page=5) for a phylogenetic implementation and
[Hill and colleagues (2017)](https://wrap.warwick.ac.uk/id/eprint/87042/1/WRAP_1-s2.0-S1755436517300191-main.pdf#page=8) for epidemic transmission parameters.
The sequence example uses [SliceSampling.jl](https://github.com/TuringLang/SliceSampling.jl) through `risk_update`.
Each evaluation still has a cost, especially if changing the parameter
also changes the tree likelihood.

## Let the computer try several strategies

**Adaptation** uses earlier iterations to choose how far or in which
directions to propose changes. [Haario and colleagues (2001)](https://projecteuclid.org/euclid.bj/1080222083) adapted
a random walk using parameter covariances.
[Jewell and colleagues (2009)](https://wrap.warwick.ac.uk/id/eprint/16601/1/WRAP_Jewell_Bayesian_analysis_emerging.pdf#page=18) used an adaptive epidemic parameter
update. [Baele and colleagues (2017)](https://doi.org/10.1093/bioinformatics/btx088) implemented multivariate
adaptation for phylogenetic parameters in BEAST. [BEAST 2](https://www.beast2.org/xml/beast.base.evolution.operator.AdaptableOperatorSampler.html) can
select among specified operators, as described by
[Douglas, Zhang and Bouckaert (2021)](https://doi.org/10.1371/journal.pcbi.1008322).
In [NIMBLE](https://r-nimble.org/manual/cha-mcmc.html),
`configureMCMC(autoBlock = TRUE)` searches for groups of parameters
to update together using the strategy of [Turek and colleagues (2017)](https://doi.org/10.1214/16-BA1008).

Pathogen's `tune_sampler` compares complete schedules and ways of
estimating the answers requested by the analyst. The [worked
example](estimation.md) explains how to use fresh chains after a pilot.
An early choice may favor a move that stays within one explanation.
Always check agreement across different starting histories.

## Average over an uncertain answer

Sometimes each saved state gives a probability as well as a yes or no.
Averaging the probabilities can reduce sampling noise. This is often
called **Rao–Blackwellization**. [Gelfand and Smith (1990)](https://doi.org/10.1080/01621459.1990.10476213) describe
using conditional distributions for estimation.

In an epidemic application, [Gibson (1996, p. 133)](https://doi.org/10.1017/S0021859600077455)
averaged parameter densities conditional on sampled infection orders.
In phylogenetics, [Minin and Suchard (2008)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2607419/)
integrated over unobserved character changes along branches.
[Volz and Frost (2013)](https://doi.org/10.1371/journal.pcbi.1003397)
averaged conditional infector probabilities over trees. Their
[rcolgem function](https://rdrr.io/rforge/rcolgem/man/phylo.source.attribution.html)
takes one or more trees along with sampling dates and epidemic trajectories.

`conditional_status` integrates over one person's possible paths while
holding the other histories and model parameters fixed. With one
uncertain acquisition in a complete SI case series, it integrates a
piecewise exponential density between the report bounds. The breakpoints
are the other acquisition times in that window. Compare the
uncertainty of the resulting answer at the same computation time. The
additional calculation can outweigh its benefit.
