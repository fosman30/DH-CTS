{smcl}
{* *! dhcts version 1.4.2 02sep2026}{...}

{title:Title}

{phang}
{bf:dhcts} {hline 2} Dua-Hollnagel Clinical Trajectory Score (DH-CTS)

{title:Syntax}

{p 8 17 2}
{cmd:dhcts,}
{cmd:outcomes(}{it:varlist}{cmd:)}
{cmd:times(}{it:varlist}{cmd:)}
[
{cmd:counts(}{it:varlist}{cmd:)}
{cmd:recurrent(}{it:numlist}{cmd:)}
{cmd:terminal(}{it:numlist}{cmd:)}
{cmd:group(}{it:varname}{cmd:)}
{cmd:horizon(}{it:#}{cmd:)}
{cmd:bootstrap(}{it:#}{cmd:)}
{cmd:seed(}{it:#}{cmd:)}
{cmd:graph(}{it:type}{cmd:)}
{cmd:tables(}{it:type}{cmd:)}
{cmd:export(}{it:filename}{cmd:)}
{cmd:generate(}{it:newvar}{cmd:)}
{cmd:state(}{it:newvar}{cmd:)}
{cmd:modifier(}{it:newvar}{cmd:)}
{cmd:replace}
{cmd:nodisplay}
]

{title:Description}

{pstd}
{cmd:dhcts} calculates the Dua-Hollnagel Clinical Trajectory Score (DH-CTS),
a hierarchy-preserving clinical burden score combining severity of the worst
outcome reached with event timing and optional recurrence.

{pstd}
Outcomes in {cmd:outcomes()} must be listed from least severe to most severe.
The command automatically assigns fixed doubling weights:
1, 2, 4, 8, 16, 32, and so forth.

{pstd}
The doubling weights are part of the DH-CTS definition and are not
user-modifiable.

{title:Required options}

{phang}
{cmd:outcomes(varlist)} specifies binary 0/1 outcome indicators ordered from
least severe to most severe.

{phang}
{cmd:times(varlist)} specifies time to first occurrence for each outcome,
in the same order as {cmd:outcomes()}.

{title:Options}

{phang}
{cmd:recurrent(numlist)} identifies the positions of outcomes that may recur.

{phang}
{cmd:counts(varlist)} supplies total event counts for outcomes identified in
{cmd:recurrent()}. The variables must be in the same order as the indices.

{phang}
{cmd:terminal(numlist)} identifies outcome positions that stop accrual of
lower-level outcome timing after the earliest such event. These outcomes may
still contribute their own timing.

{phang}
{cmd:group(varname)} specifies an optional two-level comparison variable.
When supplied, DH-CTS reports group summaries and all-pairs trajectory results.

{phang}
{cmd:horizon(#)} specifies follow-up horizon. Default is 12.

{phang}
{cmd:bootstrap(#)} requests patient-level stratified bootstrap inference for net trajectory benefit. Patients are resampled within {cmd:group()}. Specify 0 to suppress bootstrap inference; default is 0.

{phang}
{cmd:seed(#)} sets the bootstrap random-number seed. Default is 8122026.

{phang}
{cmd:graph(type)} requests one or more DH-CTS graphics. Allowed values are {cmd:hierarchy}, {cmd:trajectory}, {cmd:pairwise}, and {cmd:all}. {cmd:trajectory}, {cmd:pairwise}, and {cmd:all} require {cmd:group()}.

{phang}
{cmd:tables(type)} requests manuscript-ready tables in the Results window.
Allowed values are {cmd:main}, {cmd:recurrence}, and {cmd:all}.
{cmd:main} produces the outcome, hierarchy, group-comparison, and trajectory-
decomposition tables. {cmd:recurrence} produces recurrence distributions for
variables supplied in {cmd:counts()}. This option requires {cmd:group()}.

{phang}
{cmd:export(filename)} saves the requested tables to a Word {cmd:.docx} file.
It requires {cmd:tables()}. Existing files are replaced.

{phang}
{cmd:generate(newvar)} names the final score. Default is {cmd:dhcts_score}.

{phang}
{cmd:state(newvar)} names the highest-state variable. Default is
{cmd:dhcts_state}.

{phang}
{cmd:modifier(newvar)} names the bounded modifier. Default is
{cmd:dhcts_modifier}.

{phang}
{cmd:replace} permits replacement of existing output variables.

{phang}
{cmd:nodisplay} suppresses the standard display.

{title:Method}

{pstd}
For ordered outcome j, the fixed severity weight is

{p 12 12 2}
w_j = 2^(j-1).

{pstd}
The patient's severity tier is determined only by the most severe outcome
experienced. Severity is not additive.

{pstd}
For an outcome at time t during follow-up horizon H,

{p 12 12 2}
q(t) = (H - t)/H.

{pstd}
Earlier outcomes therefore contribute greater timing burden.

{pstd}
For outcomes identified in {cmd:recurrent()}, only events after the first add
recurrence burden, using the same fixed outcome weight.

{pstd}
The raw timing and recurrence burden L is transformed to

{p 12 12 2}
M = 0.99 * L/(1 + L).

{pstd}
Thus 0 <= M < 0.99. Since the smallest adjacent gap in the fixed doubling
hierarchy is 1, timing and recurrence cannot move a patient into the next
clinical severity tier.

{pstd}
Final score:

{p 12 12 2}
DH-CTS = severity tier + bounded trajectory modifier.

{pstd}
Higher values indicate worse clinical trajectory burden.

{title:Examples}

{pstd}
Four outcomes:

{phang2}
{cmd:. dhcts, outcomes(outc1 outc2 outc3 outc4) times(time1 time2 time3 time4)}

{pstd}
Six outcomes with recurrence for Outcomes 1 and 2:

{phang2}
{cmd:. dhcts, outcomes(outc1 outc2 outc3 outc4 outc5 outc6) times(time1 time2 time3 time4 time5 time6) recurrent(1 2) counts(count1 count2) terminal(5 6)}

{pstd}
With a treatment comparison:

{phang2}
{cmd:. dhcts, outcomes(outc1 outc2 outc3 outc4) times(time1 time2 time3 time4) recurrent(1 2) counts(count1 count2) terminal(3 4) group(treatment)}

{pstd}
With graphs and manuscript tables exported to Word:

{phang2}
{cmd:. dhcts, outcomes(outc1 outc2 outc3 outc4) times(time1 time2 time3 time4) recurrent(1 2) counts(count1 count2) terminal(3 4) group(treatment) bootstrap(1000) graph(all) tables(all) export("DHCTS_manuscript_tables.docx") replace}

{title:Pairwise group comparison}

{pstd}
When {cmd:group()} is specified, every Group 2 patient is compared with every
Group 1 patient. Lower DH-CTS is favorable.

{pstd}
Net trajectory benefit for Group 2 equals

{p 12 12 2}
P(Group 2 favorable) - P(Group 1 favorable).

{pstd}
When {cmd:bootstrap(#)} is requested, patients are sampled with replacement within group and the entire DH-CTS score and all-pairs comparison are recomputed in each replication. The bootstrap also returns percentile confidence intervals and empirical two-sided P values for the mean group difference in DH-CTS. The command reports a percentile 95% confidence interval and an empirical two-sided bootstrap P value with a +1 finite-replication correction.

{title:Stored results}

{pstd}
Use {cmd:return list} after {cmd:dhcts}. Stored results include overall score
summaries, number of outcomes, horizon, generated variable names, and, when
{cmd:group()} is supplied, group-specific means and all-pairs comparison
probabilities.

{title:Remarks}

{pstd}
The clinical hierarchy must be prespecified and clinically justified.
DH-CTS interprets the first listed outcome as least severe and the final
listed outcome as most severe.

{pstd}
Version 1.2.1 supports 2 through 30 ordered outcomes.

{title:Author}

{pstd}
Dua-Hollnagel Clinical Trajectory Score (DH-CTS), version 1.0.2.


{title:Graphs}

{phang}
{cmd:graph(hierarchy)} displays the ordered outcome hierarchy and fixed doubling weights.

{phang}
{cmd:graph(trajectory)} displays mean accumulated DH-CTS burden over follow-up for the two groups.
Only outcomes observed by each time point contribute to the curve. If recurrence counts are supplied
without recurrence event times, recurrent-event burden is incorporated at the analysis horizon.

{phang}
{cmd:graph(pairwise)} displays the proportions of all-pairs comparisons favoring Group 2,
equivalent trajectories, and favoring Group 1.

{phang}
{cmd:graph(all)} creates all three graphs. Graphs are named {cmd:DHCTS_Hierarchy},
{cmd:DHCTS_Trajectory}, and {cmd:DHCTS_Pairwise}.


{title:Authors and affiliations}

{pstd}
Fauzia Hollnagel, PhD. Department of Medicine, School of Medicine and Public Health, University of Wisconsin-Madison, Madison, WI

{pstd}
Anahita Dua, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA

{pstd}
Shiv Patel, BA. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA

{pstd}
Shezan Fouzdar, MBBS, MS. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA

{pstd}
Marc Bonaca, MD. Department of Cardiovascular Medicine, University of Colorado School of Medicine, Denver, CO

{pstd}
Isabella Cieri, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA

{pstd}
Adriana Rodriguez, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA

{pstd}
Radha Bansal, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA

{pstd}
Swechha Bhatt, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA

{title:Citation}

{pstd}
If you use DH-CTS in published work, please cite the Dua-Hollnagel Clinical
Trajectory Score methodology and the DH-CTS Stata software.


{title:Additional graphs}

{phang}
{cmd:graph(classification)} displays patient-level DH-CTS burden within ordered
clinical-state classes. Jitter is used only for visualization and does not alter
the DH-CTS values.

{phang}
{cmd:graph(netbenefit)} displays the overall cross-group pairwise result and the
hierarchical attribution of the Group 2 advantage to clinical severity, event
timing, and recurrence.

{title:Net-benefit attribution}

{pstd}
The prespecified attribution hierarchy is clinical severity, then event timing
when severity is equal, then recurrence when both severity and timing are equal,
and finally equivalent trajectory.

{pstd}
Domain-specific net contributions equal the Group 2 advantage percentage minus
the Group 1 advantage percentage within that attribution domain.


{title:Version 1.2.1}

{pstd}
Version 1.2.1 fixes numeric formatting in graphical output and improves
clinical-state labeling in {cmd:graph(classification)}. Variable labels are used
when available; otherwise the variable name is displayed.

{title:Version 1.3.0}

{pstd}
Version 1.3.0 adds {cmd:tables()} and {cmd:export()} for manuscript-ready
tables. The stratified patient-level bootstrap now also retains percentile
confidence intervals for Group 2-favorable, Group 1-favorable, and equivalent
trajectory proportions. These intervals do not treat cross-group patient pairs
as statistically independent.

{title:Version 1.3.1}

{pstd}
Version 1.3.1 corrects the parser declarations for optional table confidence-
interval and P-value inputs.

{title:Version 1.3.2}

{pstd}
Version 1.3.2 simplifies the internal table-helper interface by passing point
estimates and bootstrap results in temporary matrices. No DH-CTS calculations
or inferential methods were changed.

{title:Version 1.3.3}

{pstd}
Version 1.3.3 corrects signed percentage-point formatting in the trajectory-
decomposition table and its Word export.

{title:Version 1.4.0}

{pstd}
Version 1.4.0 normalizes missing recurrence counts to zero when the associated
outcome indicator is zero and adds the recurrence-burden analysis to
{cmd:tables(recurrence)} and {cmd:tables(all)}. Recurrence burden is the weighted
number of events after the first event, using the DH-CTS outcome weights.

{title:Version 1.4.1}

{pstd}
Version 1.4.1 corrects signed-value formatting in {cmd:graph(netbenefit)} and
uses separate lines for each treatment group in the attribution domains to
prevent overlapping labels.

{title:Version 1.4.2}

{pstd}
Version 1.4.2 corrects numeric-cell formatting in the {cmd:putdocx} manuscript-
table export, preventing {cmd:r(101)} when {cmd:export()} is specified.
