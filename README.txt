Dua-Hollnagel Clinical Trajectory Score (DH-CTS)
==================================================

Stata command: dhcts
Version: 1.4.2
Date: 2 September 2026

CONTENTS
--------
dhcts.ado      Main Stata command
_dhcts_bootcalc.ado  Bootstrap helper program
_dhcts_tables.ado  Manuscript-table helper program
dhcts.sthlp    Stata help file
dhcts.pkg      Package manifest
stata.toc      Package table of contents
README.txt     This file

CORE DESIGN
-----------
1. Enter outcomes from least severe to most severe.
2. DH-CTS assigns fixed doubling weights automatically:
      Outcome 1 = 1
      Outcome 2 = 2
      Outcome 3 = 4
      Outcome 4 = 8
      Outcome 5 = 16
      Outcome 6 = 32
      ...
3. The most severe outcome reached determines the severity tier.
4. Event timing contributes through q(t) = (H-t)/H.
5. Recurrence is optional.
6. The timing/recurrence modifier is bounded below 0.99.
7. Higher DH-CTS means worse clinical trajectory.

LOCAL INSTALLATION
------------------
In Stata:

    sysdir

Copy dhcts.ado and dhcts.sthlp into the PERSONAL ado directory, then run:

    discard
    which dhcts
    help dhcts

BASIC EXAMPLE
-------------
dhcts, ///
    outcomes(outc1 outc2 outc3 outc4) ///
    times(time1 time2 time3 time4)

WITH RECURRENCE
---------------
dhcts, ///
    outcomes(outc1 outc2 outc3 outc4 outc5 outc6) ///
    times(time1 time2 time3 time4 time5 time6) ///
    recurrent(1 2) ///
    counts(count1 count2) ///
    terminal(5 6)

WITH TWO-GROUP COMPARISON
-------------------------
dhcts, ///
    outcomes(outc1 outc2 outc3 outc4) ///
    times(time1 time2 time3 time4) ///
    recurrent(1 2) ///
    counts(count1 count2) ///
    terminal(3 4) ///
    group(treatment)

The group() option requires exactly two nonmissing numeric values.

Version 1.0.6 adds patient-level stratified bootstrap inference for net trajectory
benefit. Use bootstrap(#), for example bootstrap(1000), together with group().

BOOTSTRAP EXAMPLE
-----------------
dhcts, ///
    outcomes(outc1 outc2 outc3 outc4) ///
    times(time1 time2 time3 time4) ///
    recurrent(1 2) ///
    counts(count1 count2) ///
    terminal(3 4) ///
    group(treatment) ///
    bootstrap(1000) ///
    seed(8122026)

The bootstrap resamples patients within group, recomputes DH-CTS and the
all-pairs net trajectory benefit, and reports a percentile 95% confidence
interval and empirical two-sided bootstrap P value.

GRAPH EXAMPLE
-------------
dhcts, ///
    outcomes(outc1 outc2 outc3 outc4) ///
    times(time1 time2 time3 time4) ///
    recurrent(1 2) ///
    counts(count1 count2) ///
    terminal(3 4) ///
    group(treatment) ///
    bootstrap(1000) ///
    graph(all) ///
    replace

Available graph options:
    graph(hierarchy)
    graph(trajectory)
    graph(pairwise)
    graph(all)

Named graphs:
    DHCTS_Hierarchy
    DHCTS_Trajectory
    DHCTS_Pairwise

Trajectory note:
If only total recurrence counts are supplied and recurrence event times are not
available, recurrent-event burden is incorporated at the analysis horizon in
the trajectory plot. The final plotted group means therefore equal the final
12-month DH-CTS group means.

VERSION 1.2.0 HIERARCHY FIGURE
-------------------------------
graph(hierarchy) now uses the presentation-style DH-CTS concept diagram:
- horizontal progression of ordered outcomes
- connecting arrows showing increasing clinical severity
- distinct outcome symbols
- fixed doubling weights shown above each outcome
- Severity + Timing + Recurrence framework
- DH-CTS = Severity Tier + Trajectory Modifier

For four outcomes, the default presentation palette is:
Outcome 1: blue square
Outcome 2: gold diamond
Outcome 3: orange triangle
Outcome 4: red circle

Outcome labels are taken from Stata variable labels when available; otherwise
the variable names are displayed.

VERSION 1.2.0 TRAJECTORY CURVE
-------------------------------
graph(trajectory) now evaluates accumulated DH-CTS at integer monthly time
points from month 0 through horizon(). It plots the two group mean trajectories
and annotates the final mean difference. If bootstrap() is requested, the
12-month percentile bootstrap CI and empirical P value for the mean difference
are included in the graph note.

Graph name:
    DHCTS_Trajectory

Example:
    graph display DHCTS_Trajectory

VERSION 1.2.0 PAIRWISE GRAPH
----------------------------
graph(pairwise) displays:
- Group 2 favorable percentage
- Equivalent trajectory percentage
- Group 1 favorable percentage
- Net trajectory benefit for Group 2
- Bootstrap 95% CI and empirical P value when bootstrap() is requested

The graph uses the value labels attached to group() when available.

Graph name:
    DHCTS_Pairwise

Example:
    graph display DHCTS_Pairwise



Authors and affiliations:
Fauzia Hollnagel, PhD. Department of Medicine, School of Medicine and Public Health, University of Wisconsin-Madison, Madison, WI
Anahita Dua, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
Shiv Patel, BA. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
Shezan Fouzdar, MBBS, MS. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
Marc Bonaca, MD. Department of Cardiovascular Medicine, University of Colorado School of Medicine, Denver, CO
Isabella Cieri, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
Adriana Rodriguez, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
Radha Bansal, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
Swechha Bhatt, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA

Citation:
If you use DH-CTS in published work, please cite the Dua-Hollnagel Clinical Trajectory Score methodology and the DH-CTS Stata software.

VERSION 1.2.0
-------------
Added:
  graph(classification)
  graph(netbenefit)

Named graphs:
  DHCTS_Classification
  DHCTS_NetBenefit

The net-benefit driver analysis uses the prespecified hierarchy:
severity -> timing -> recurrence -> equivalent trajectory.

VERSION 1.2.1
-------------
- Fixed invalid %format errors in graph output.
- Improved classification-axis outcome labeling.
- Preserved all v1.2.0 analyses and graph options.

VERSION 1.3.0
-------------
- Added tables(main), tables(recurrence), and tables(all).
- Added export("filename.docx") for Word output.
- Added patient-level bootstrap percentile confidence intervals for the
  Group 2-favorable, Group 1-favorable, and equivalent-trajectory proportions.
- Added manuscript tables for outcomes, hierarchy/state distribution, the
  two-group DH-CTS comparison, trajectory-advantage decomposition, and
  recurrence distributions.

TABLE AND WORD EXPORT EXAMPLE
-----------------------------
dhcts, ///
    outcomes(outc1 outc2 outc3 outc4) ///
    times(time1 time2 time3 time4) ///
    recurrent(1 2) ///
    counts(count1 count2) ///
    terminal(3 4) ///
    group(treatment) ///
    bootstrap(1000) ///
    seed(8122026) ///
    graph(all) ///
    tables(all) ///
    export("DHCTS_manuscript_tables.docx") ///
    replace

VERSION 1.3.1
-------------
- Corrected optional numeric syntax declarations in the manuscript-table
  helper for compatibility with Stata's syntax parser.

VERSION 1.3.2
-------------
- Replaced the long internal numeric-option interface for manuscript tables
  with temporary point-estimate and bootstrap-result matrices.
- No score calculations, pairwise comparisons, or bootstrap methods changed.

VERSION 1.3.3
-------------
- Corrected signed percentage-point formatting in Table 4 and Word output.

VERSION 1.4.0
-------------
- Normalized recurrence counts consistently with the DH-CTS score: zero when
  the event indicator is zero and one when the event occurred but its count is
  missing.
- Added weighted patient-level recurrence burden, stratified bootstrap
  inference for its group mean difference, all-pairs comparisons, and
  same-severity pairwise comparisons.
- Added the recurrence-burden table to Results and Word output.

VERSION 1.4.1
-------------
- Corrected blank signed values in graph(netbenefit), including the overall
  net benefit, CI limits, and domain-specific net contributions.
- Split group-specific attribution percentages across two lines to prevent
  overlapping text.

VERSION 1.4.2
-------------
- Corrected putdocx numeric-cell formatting syntax so tables(all) with
  export() creates the requested Word document instead of ending with r(101).
