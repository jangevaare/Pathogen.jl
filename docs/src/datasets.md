# Data, provenance and reuse

Start with what was actually observed. A sequence has a collection date.
An admission is a contact with a hospital. A swab records a result at a
visit. Translating any of these into an infection time needs a model or an
explicit convention.

## Choose a dataset by question

| Question | Unit of analysis | Example |
|:--|:--|:--|
| Could a positive period occur between two negative tests? | Gaps between visits to the same animal | [Bighorn sheep](panels.md) |
| Do the other person's results change the estimate? | Two swabs for each member of a household | [Paired household observations](panels.md) |
| What affects the number of secondary cases? | Four-person households with a single primary case | [Dutch CoKids study](cokids.md) |
| Does contact frequency tell the same story as duration? | Encounter counts and total seconds for 15 pairs | [Kenyan proximity sensors](contacts.md) |
| How does a threshold change the comparison of two groups? | Reports and denominators by voyage | [Passengers and crew](voyages.md) |
| Do different outcomes occur at different times? | Days since a recorded admission | [Danish registers](endpoints.md) |
| What can a published total tell us about individual covariates? | Two fictional contact lists with the same totals | [Flu Watch exercise](endpoints.md) |
| Can we recover who infected whom? | Simulated sample dates and sequences, with hidden validation labels | [Reconstruct a 30-case outbreak](reconstruction.md) |
| Can the treatment of introductions change the conclusion? | Daily COVID-19 notifications by likely source | [New South Wales](reproduction.md) |
| Can the model reproduce the peak and the final count together? | Daily symptom onsets among hospital staff | [Nine days of reports](../examples/onsets/onsets.ipynb) |
| What changes with school, household or distance? | Recorded measles cases | [Hagelloch](../examples/hagelloch/hagelloch.ipynb) |
| What can inspections tell us about infection times? | Plant locations and reports | [Tomato spotted wilt virus](../examples/tomato/tomato.ipynb) |

### Gastroenteritis among hospital staff

[Cáceres and colleagues](https://pubmed.ncbi.nlm.nih.gov/9552183/) reported
28 cases among 89 staff members. A case required both vomiting and
diarrhea. The staff survey dated symptoms by onset. The patients
were a separate group. The notebook uses the nine
daily counts for 5–13 January 1996 from the series in Figure 2 of
[Douwes-Schultz and colleagues](https://arxiv.org/abs/2602.15007).
[O’Neill and Kypraios](https://arxiv.org/abs/1411.7888) give the same
series through the last onset. We include the following day with zero
onsets. Only the staff counts enter the calculation.

The example assigns each onset an anonymous row. The other 61 rows
represent people with no reported onset during follow-up. All rows have
identical rates given the number of earlier onsets. The series has no
individual contact records. These artificial labels cannot support
inferences about particular people or transmission pairs.

### Hagelloch measles records

Pfeilsticker's [1863 dissertation](https://archive.org/details/beitrgezurpatho00pfeigoog)
describes the 1861 outbreak. Oesterle reanalysed it in 1992. The
[Hagelloch data dictionary](https://surveillance.r-forge.r-project.org/pkgdown/reference/hagelloch.html)
describes the records for 188 children. The notebook contains the data
used in the fit. Day zero is 30 October 1861. The 69 family identifiers
refer to 56 locations. Twelve locations have more than one family.
The household indicator means a shared recorded location. Class zero
contributes no classroom contact. The assumed end of infectiousness uses the earlier of
death, when recorded, and four days after the rash. These are modelling
choices. They affect which contacts and dates can explain a case.

[Angevaare and colleagues, section 6](https://www.jstatsoft.org/article/view/v104i04)
describe the adaptation of these data for Pathogen.
[Aaby, Thoma and Dietz](https://www.sciencedirect.com/science/article/abs/pii/S0163445322000743)
studied 187 cases from 1861. Here we retain the January 1862 case
(child 141). The `complications` column in the archived extract has the
same value for every child. We exclude it from the notebook. The records
do not give recovery dates.

The [derived case reports](../examples/data/hagelloch/measles_hagelloch_1861_observations.csv)
and [individual records](../examples/data/hagelloch/measles_hagelloch_1861_risk_factors.csv)
are in the same order. The notebook uses the row number as the child identifier.
The reported dates constrain the history. The fit estimates transmission
links from the dates and covariates.

### Greenhouse inspections

Hughes, McRoberts, Madden and Nelson (1997) describe the pepper study in
[*Validating mathematical models of plant-disease progress in space and time*](https://doi.org/10.1093/imammb/14.2.85).
Warriyar and Deardon (2018) distributed the [observations and
coordinates](https://CRAN.R-project.org/package=EpiILM) in version 1.4.2
of EpiILM. The records reconstruct first detections from maps of 520
pepper plants at seven inspections. The notebook multiplies each visit
number by 14. This assumes a regular two-week interval.
The model starts at visit three (day 42), when 13 plants had tested
positive. A further 314 tested positive later and 193 remained undetected.
Perfect detection means a plant with no positive result stayed
susceptible through day 98. A first positive after entry places
acquisition in the preceding 14 days.
An analysis allowing missed infections would need a detection model.

The [locations](../examples/data/tomato/plant_locations.csv) give a row
number and two coordinates per plant. The [inspection records](../examples/data/tomato/infection_observations.csv)
give the first positive day in the same order. `NaN` denotes no positive inspection.

## Sources for the worked analyses

The preparation notes below describe the changes from each source. The
examples include only what each calculation requires.
Credit the original authors if you reuse their data. The software licence
does not replace any dataset's own terms.

For a new study, distinguish a recorded negative, a missed visit and
a person outside surveillance. Keep any simulation truth in a separate
file. Document the denominator, the unit of time, permission to reuse
the data and every exclusion before choosing a sampler.

### Bighorn sheep

Brittany Wagler, Rachel Smiley, Jack Gavin and Kevin Monteith (2026),
*Long-term carriage of Mycoplasma ovipneumoniae in bighorn sheep and
implications for test and remove protocols*. [Zenodo, version 3](https://doi.org/10.5281/zenodo.21270906)
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
[Study](https://doi.org/10.1002/ecs2.70766) ·
[Original file](https://zenodo.org/records/21270906/files/movi.csv?download=1) ·
[Derived intervals](../examples/sheep/intervals.csv) · [Source notice](../examples/sheep/NOTICE.txt).

Order test results for each animal by capture date. Keep the herd, replace
animal identifiers with sequential labels and measure days since the
animal's first test. Pair adjacent observations for each animal. The
columns `start_positive` and `end_positive` use 1 for a positive result
and 0 for a negative result. The 662 source rows have no repeated
animal–date pair. Animals seen only once contribute no intervals.

### Two-person households

William S. Hart and colleagues (2022), *Inference of the SARS-CoV-2
generation time using UK household data*, eLife 11:e70767,
[Figure 1 source data 1](https://elifesciences.org/articles/70767/figures).
[Article](https://doi.org/10.7554/eLife.70767) · [eLife terms](https://elifesciences.org/terms)
and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ·
[Workbook](https://cdn.elifesciences.org/articles/70767/elife-70767-fig1-data1-v2.xlsx) ·
[Aggregate used here](../examples/households/uk_pcr_pairs.csv) · [Source notice](../examples/households/NOTICE.txt).

From the released workbook, require exactly two listed members and a
reported size of two. Keep households with dated PCR results for both
members on both follow-up visits, a shared date at each visit and a
positive elapsed time. Exclude the initial recruitment test from this
calculation. Group by elapsed days and four binary results. The index
person is the recruited case. The file contains household counts without
identifiers or calendar dates. This particular subset addresses a different
question from the published generation-time analysis.

### CoKids household counts

Michiel van Boven and colleagues (2024), [Dutch household study](https://doi.org/10.1371/journal.pcbi.1011832)
and [archived data, version 1.0](https://doi.org/10.5281/zenodo.10534386),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
[Counts](../examples/cokids/households.csv) · [Source notice](../examples/cokids/NOTICE.txt).

Use the [final-size table](https://github.com/mvboven/sars2-households/blob/v1.0/data/data_finalsize_stan_05072022)
alone. The columns prefixed `a`, `n` and `j` count primary cases, other
members and secondary cases by age group. Keep exactly two children and
two adults, no adolescents and one primary case. Group by the primary
case's age band and the total number of secondary cases. To verify the
eight counts, call `CoKids.regroup(file)` on the archived file.

The separate [individual risk table](https://github.com/mvboven/sars2-households/blob/v1.0/data/data_escape_stan_05072022)
has primary or co-primary flags in 49 households. Of the 59 outbreak
households in the final-size table, 45 have a flag in the risk table.
The two analyses have different inclusion criteria. In ten households,
the outbreak begins on the last day at risk with no such flag. We keep
the authors' primary classifications from the final-size table and
make no inference here about the risk of introduction.

### Kenyan household contacts

Moses C. Kiti and colleagues (2016), [wearable sensors in rural Kenya](https://doi.org/10.1140/epjds/s13688-016-0084-2).
[SocioPatterns release](https://sociopatterns.org/datasets/kenyan-households-contact-network/)
under [CC0](https://creativecommons.org/publicdomain/zero/1.0/) ·
[Source archive](https://sociopatterns.org/assets/data/scc2034_household_contact_dataset.zip) ·
[Definitions](https://sociopatterns.org/assets/data/scc2034_variables_dictionary.txt) ·
[Pair totals](../examples/contacts/pairs.csv) ·
[Source notice](../examples/contacts/NOTICE.txt).

Use the within-household file and keep household L, the smallest of
five. Count all 1,365 records from 25–27 April 2012. Group by unordered
pair and sum duration in seconds. More than one contact can have the
same hour and duration. Removing identical rows would change the counts.
The extract contains 15 pairs and 63,360 seconds summed over pairs.
Different pairs can be in contact at the same time.

The records cover 6 am to 8 pm on each of three days. We use both
measures as fixed covariates. The illustration makes no claim about
nighttime contacts or infection in these households. The source archive
also contains between-household contacts which we leave out.

### Passengers and crew

The US Centers for Disease Control and Prevention (CDC) developed the
[2024 outbreak table](https://www.cdc.gov/vessel-sanitation/cruise-ship-outbreaks/earlier-outbreaks.html).
It is available free on the agency's website. These data and links
imply no endorsement by CDC, ATSDR, HHS or the US Government.
[Public domain terms](https://www.cdc.gov/other/agencymaterials.html) ·
[Integer counts](../examples/voyages/counts.csv) · [Source notice](../examples/voyages/NOTICE.txt).

Keep the 15 rows labelled norovirus in the order of the 2024 section.
One voyage continued into January 2025. Use the two reported counts
and group sizes. For example, in the ninth of these rows 128 of 1,959
gives 6.53%. The table prints 5.57%. We use the integers throughout.
The calculation concerns reported illness during listed outbreaks.
See the [posting rules](https://www.cdc.gov/vessel-sanitation/cruise-ship-outbreaks/index.html)
before interpreting differences between groups.

### Danish admissions

Matthew Phelps, [CholeraDataDK 0.0.1.24](https://github.com/matthew-phelps/CholeraDataDK/tree/cc37128c055b50cf268915621afdbfff24abd614),
[CC0](https://github.com/matthew-phelps/CholeraDataDK/blob/cc37128c055b50cf268915621afdbfff24abd614/DESCRIPTION).
The package credits Emma Davidson for transcription and Mads Perner
for locating the records. [Preparation](https://github.com/matthew-phelps/CholeraDataDK/blob/cc37128c055b50cf268915621afdbfff24abd614/data-raw/case-data.R) ·
[Derived file](../examples/admissions/admissions.csv) · [Source notice](../examples/admissions/NOTICE.txt).

The source CSV has 254 rows. Follow the package's exclusion of the
Frederikshavn row dated 4 September 1853. Use 8 July as calendar day zero.
Retain town, admission day, days until exit and outcome, with blank entries
where unknown. The 118 town-days on a common calendar include 36 with
no recorded admissions. The [duration example](endpoints.md)
resets time zero at each admission.

### Flu Watch

Sarah Beale, Dan Lewer, Robert W. Aldridge, Anne M. Johnson, Maria Zambon,
Andrew Hayward and Ellen Fragaszy (2020), *Household Transmission of
Seasonal Coronavirus Infections: Results from the Flu Watch cohort study*.
[UCL version 1](https://doi.org/10.5522/04/12383873.v1) under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ·
[Article and Table 2](https://doi.org/10.12688/wellcomeopenres.16055.1).

The [contact file](https://ndownloader.figshare.com/files/22819427)
and [outbreak file](https://ndownloader.figshare.com/files/22819442)
supply the totals used by our [synthetic generator](../examples/flu-watch/synthetic.jl).
[Source notice](../examples/flu-watch/NOTICE.txt).
The generated episode sizes, labels and their association with case
status are invented. No individual records are copied. The separately
published [onset differences](https://ndownloader.figshare.com/files/22819439)
describe symptoms among cases. They do not specify follow-up times for
contacts without symptoms.

### Simulated dates and parents

Thibaut Jombart (2016), [`fake_outbreak`](https://cran.r-project.org/web/packages/outbreaker2/refman/outbreaker2.html#fake_outbreak)
in [outbreaker2 1.1.4](https://cran.r-project.org/package=outbreaker2).
The [MIT notice](../examples/dates-and-parents/NOTICE.txt) applies to the
three derived CSVs. Keep it with any copies.

The original row order reveals infection order. We permuted the labels
once (seed 805828), moved each sequence with its host and remapped the
parent identifiers. The [sample dates](../examples/dates-and-parents/sample.csv)
are separate from the [validation labels](../examples/dates-and-parents/validation.csv).
The [alignment](../examples/dates-and-parents/patterns.csv) groups
identical columns and keeps their counts, including constant columns.
This preserves the sequence likelihood for the independent, identically
distributed sites used here. The site order cannot be recovered. The
original data include contact information omitted from the [reconstruction](reconstruction.md).

### New South Wales notifications

[NSW COVID-19 cases by likely source of infection](https://data.nsw.gov.au/data/dataset/nsw-covid-19-cases-by-likely-source-of-infection),
19 November 2021. © State of New South Wales NSW Ministry of Health.
For current information go to [www.health.nsw.gov.au](https://www.health.nsw.gov.au/).
[Creative Commons Attribution](https://opendefinition.org/licenses/cc-by/) ·
[Source CSV](https://data.nsw.gov.au/data/dataset/c647a815-5eb7-4df6-8c88-f9c537a4f21e/resource/2f1ba0f3-8c21-4a86-acaf-444be4401a6d/download/confirmed_cases_table3_likely_source.csv) ·
[Daily counts](../examples/notifications/daily.csv) · [Source notice](../examples/notifications/NOTICE.txt).

Group records by notification date from 9 March through 30 April 2020.
Count all three categories beginning with `Locally acquired` together.
Keep the overseas and interstate categories separate in the file. All
2,977 records in this interval fall into one of those groups. Every day
has at least one notification. The publisher suppressed earlier dates.
These totals describe confirmed cases by usual residence. An assignment
of likely source can change as investigations proceed.
