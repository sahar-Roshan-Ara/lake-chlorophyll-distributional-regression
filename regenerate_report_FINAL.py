"""Regenerate the PDF and project README from R's exported tables.

Run with Python 3 and ReportLab after executing the two R scripts.
"""
import csv
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT, TA_RIGHT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle


HERE = Path(__file__).resolve().parent
SUP = HERE / "supplement"
TITLE = "Advancing Environmental Risk Prediction through Distributional Regression"
AUTHOR = "Sahar Roshan Ara"
EPA = "https://www.epa.gov/national-aquatic-resource-surveys/data-national-aquatic-resource-surveys"
METADATA = "https://www.epa.gov/sites/default/files/2014-10/nla2007_trophic_conditionestimate_info_20091123.txt"
PAPER = "https://doi.org/10.1198/016214506000001437"
GAULSS = "https://stat.ethz.ch/R-manual/R-devel/library/mgcv/html/gaulss.html"
PDF = "lake_chlorophyll_distributional_regression_report_FINAL.pdf"


def rows(name):
    with (SUP / f"{name}_FINAL.csv").open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


study = {row["item"]: float(row["value"]) for row in rows("study_summary")}
clean = {row["item"]: int(row["count"]) for row in rows("cleaning_counts")}
seed1 = {row["model"]: row for row in rows("split_scores") if row["seed"] == "1"}
diag = {row["model"]: row for row in rows("fit_diagnostics") if row["seed"] == "1"}
repeated = {(row["baseline"], row["metric"]): row for row in rows("repeated_split_summary")
            if row["sample"] == "converged"}
session = (SUP / "session_info_FINAL.txt").read_text(encoding="utf-8")
r_version = session.splitlines()[0].split()[2]
mgcv_version = session.split("mgcv_")[1].split()[0]
CHECKS = ("log_score", "crps", "coverage90", "brier10", "brier50")
primary = [seed1[f"Model {i}"] for i in range(2)]
old = seed1["Model 1 default k"]
n = int(study["test_n"])
converged = int(repeated["Model 0", "log_score"]["eligible"])


def f(row, field, digits=6):
    return f"{float(row[field]):.{digits}f}"


def delta(base, metric, digits=6):
    return f(repeated[base, metric], "mean_difference", digits)


def wins(base, metric):
    return repeated[base, metric]["model1_better"]


def rate(value):
    return f"{100 * int(value) / n:.1f}%"


class Report:
    def __init__(self):
        self.story = []
        self.ink = colors.HexColor("#173439")
        self.accent = colors.HexColor("#11685F")
        self.muted = colors.HexColor("#43585F")
        self.frame_width = A4[0] - 112
        self.styles = {
            "title": ParagraphStyle("title", fontName="Helvetica-Bold", fontSize=25, leading=29,
                                    textColor=self.ink, spaceAfter=9),
            "subtitle": ParagraphStyle("subtitle", fontName="Helvetica", fontSize=12, leading=15,
                                       textColor=self.accent, spaceAfter=9),
            "section": ParagraphStyle("section", fontName="Helvetica-Bold", fontSize=15, leading=18,
                                      textColor=self.ink, spaceBefore=12, spaceAfter=5, keepWithNext=True),
            "body": ParagraphStyle("body", fontName="Helvetica", fontSize=10.3, leading=14.3,
                                   textColor=self.ink, spaceAfter=7),
            "caption": ParagraphStyle("caption", fontName="Helvetica", fontSize=9, leading=12,
                                      textColor=self.muted, spaceBefore=4, spaceAfter=7),
            "label": ParagraphStyle("label", fontName="Helvetica", fontSize=9, leading=10.5,
                                    textColor=self.ink, alignment=TA_LEFT),
            "number": ParagraphStyle("number", fontName="Helvetica", fontSize=9, leading=10.5,
                                     textColor=self.ink, alignment=TA_RIGHT),
        }

    def p(self, content, style="body"):
        self.story.append(Paragraph(content, self.styles[style]))

    def figure(self, name, caption, width=None):
        width = width or self.frame_width
        path = str(HERE / "figures" / f"{name}_FINAL.png")
        native_width, native_height = ImageReader(path).getSize()
        image = Image(path, width=width, height=width * native_height / native_width)
        self.story.append(image)
        self.p(caption, "caption")

    def table(self, data, first_column, second_column=None):
        if second_column is None:
            col_widths = [first_column] + [(self.frame_width - first_column) / (len(data[0]) - 1)] * (len(data[0]) - 1)
        else:
            col_widths = [first_column, second_column, self.frame_width - first_column - second_column]
        contents = [[Paragraph(str(cell), self.styles["label" if i == 0 else "number"])
                     for i, cell in enumerate(row)] for row in data]
        table = Table(contents, colWidths=col_widths, hAlign="LEFT")
        table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#D6E9E5")),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#F1F6F5")]),
            ("LINEBELOW", (0, -1), (-1, -1), 0.6, colors.HexColor("#A7BCBA")),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
            ("TOPPADDING", (0, 0), (-1, -1), 5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ]))
        self.story.append(table)

    def page(self, canvas, document):
        width, height = A4
        canvas.setTitle(TITLE)
        canvas.setAuthor(AUTHOR)
        canvas.setStrokeColor(colors.HexColor("#B5CBC7"))
        canvas.line(50, height - 38, width - 50, height - 38)
        canvas.line(50, 42, width - 50, 42)
        canvas.setFillColor(self.muted)
        canvas.setFont("Helvetica", 8.4)
        canvas.drawString(50, 27, "Sahar Roshan Ara  /  Independent research project  /  December 2026")
        canvas.drawRightString(width - 50, 27, str(document.page))

    def write(self):
        doc = SimpleDocTemplate(str(HERE / PDF), pagesize=A4, leftMargin=50, rightMargin=50,
                                topMargin=54, bottomMargin=54, title=TITLE, author=AUTHOR)
        doc.build(self.story, onFirstPage=self.page, onLaterPages=self.page)


def build_report():
    report = Report()
    p = report.p
    p(TITLE, "title")
    p("A first-visit analysis of lake chlorophyll-a in the US EPA National Lakes Assessment 2007", "subtitle")
    p(AUTHOR)
    p("Research question", "section")
    p("Chlorophyll-a is an indicator of algal biomass. This study asks whether a nutrient-dependent "
      "conditional spread improves held-out predictive distributions of chlorophyll-a and probabilities "
      "of exceeding two concentrations, given concurrent total phosphorus (TP) and total nitrogen (TN).")
    p("Data and design", "section")
    p(f"The supplied EPA Trophic Condition Estimate file contained {clean['raw_rows']:,} records for "
      f"{clean['unique_sites']:,} sites. Each of the {clean['visit2_rows']} revisits had a matching first "
      f"visit. Visit 1 was the index visit for chemistry and chlorophyll-a. After excluding "
      f"{clean['excluded_incomplete']} first visits with missing chlorophyll-a, the analysis used "
      f"{clean['analytical_lakes']:,} lakes ({clean['probability_lakes']:,} probability and "
      f"{clean['reference_lakes']} reference lakes). EPA documents all three concentrations in µg/L. "
      f"Observed chlorophyll-a had median {study['chl_median']:.3f} and interquartile range "
      f"{study['chl_q1']:.2f}–{study['chl_q3']:.2f} µg/L.")
    p(f"Random splits were made by lake after first-visit selection. Seed 1 assigned {int(study['training_n'])} "
      f"training and {n} test lakes. A further {converged} splits used seeds 101–150. Both models "
      "used the same lakes per partition and were fitted unweighted. Log transformations were natural logs.")
    p("Predictive models and scores", "section")
    p("Model 0 was a Gaussian additive model for log chlorophyll-a with separate smooth terms for log TP "
      "and log TN, constant residual SD and GCV smoothing. Model 1 used the same mean terms with separately "
      "estimated smooths and REML smoothing. In its <i>mgcv::gaulss()</i> scale predictor, both nutrient "
      "smooths used basis dimension <i>k</i> = 4. The logb link gives SD = 0.01 + exp(scale predictor). "
      "A REML version of Model 0 checked sensitivity to the baseline smoothing criterion.")
    p("Negative log predictive density and CRPS were evaluated on the log scale. PIT was the fitted "
      "Gaussian CDF at each held-out log outcome. Coverage used equal-tailed 90% intervals. For each "
      "threshold <i>t</i>, the Brier score used the Gaussian upper-tail probability at log(<i>t</i>) "
      "and the observed event chlorophyll-a &gt; <i>t</i> on the original scale.")
    report.table([
        ["<b>Model</b>", "<b>Log score</b>", "<b>CRPS</b>", "<b>90% coverage</b>",
         "<b>Brier &gt; 10</b>", "<b>Brier &gt; 50</b>"],
        ["Model 0", *(f(primary[0], key) for key in CHECKS)],
        ["Model 1", *(f(primary[1], key) for key in CHECKS)],
    ], 70)
    p(f"<b>Table 1.</b> Seed-1 test scores. Lower is better for losses. Test events numbered "
      f"{primary[0]['events10']}/{n} ({rate(primary[0]['events10'])}) above 10 µg/L and "
      f"{primary[0]['events50']}/{n} ({rate(primary[0]['events50'])}) above 50 µg/L.", "caption")

    report.story.append(PageBreak())
    p("Predictive performance across splits", "section")
    report.table([
        ["<b>Loss</b>", "<b>Mean reduction</b>", "<b>Splits favoring Model 1</b>"],
        *[[label, delta("Model 0", key), f"{wins('Model 0', key)}/{converged}"] for key, label in
          (("log_score", "Log score"), ("crps", "CRPS"), ("brier10", "Brier &gt; 10 µg/L"),
           ("brier50", "Brier &gt; 50 µg/L"))],
    ], 190, 119)
    p("<b>Table 2.</b> Mean paired loss reduction is Model 0 minus Model 1. Both primary models "
      "converged in all repeats. Split results are descriptive because partitions overlap.", "caption")
    p(f"The CRPS reduction was about {100 * float(repeated['Model 0', 'crps']['mean_difference']) / float(repeated['Model 0', 'crps']['mean_model0']):.1f}% "
      "of the baseline mean CRPS. The lower threshold showed a modest improvement. At 50 µg/L, the "
      "mean difference was near zero across splits and Model 1 scored worse on seed 1. "
      f"Using the REML baseline, Model 1 had lower log score in {wins('Model 0 REML','log_score')}/{converged} "
      f"and lower CRPS in {wins('Model 0 REML','crps')}/{converged} splits.")
    p("Conditional spread and exceedance", "section")
    p(f"Seed-1 predicted log-scale SD had median {study['model1_sd_median']:.2f} and IQR "
      f"{study['model1_sd_q1']:.2f}–{study['model1_sd_q3']:.2f} for Model 1, with a maximum of "
      f"{study['model1_sd_max']:.2f}. Model 0 used SD {study['model0_sd']:.2f}. Model 1's scale describes "
      "between-lake dispersion conditional on both nutrients at one visit. Sparse data at jointly extreme "
      f"nutrient values limit interpretation. Only {clean['analytical_tn_over_10000']} analytical lakes had TN above 10,000 µg/L.")
    report.figure("fig4_spread", "<b>Figure 1.</b> Model 1 predicted SD on the log scale at held-out TP/TN "
                  "pairs. The dashed guide marks the constant SD from Model 0.", 400)
    report.figure("fig6_exceedance", "<b>Figure 2.</b> Model 1 exceedance curves at three training-set TN "
                  "quantiles. The curves are clipped to the training TP/TN convex hull and the 5–500 µg/L "
                  "TP display window. Some combinations within the hull remain sparsely observed.", 243)

    report.story.append(PageBreak())
    p("Calibration and residual shape", "section")
    report.figure("fig5_pit", "<b>Figure 3.</b> Seed-1 PIT histograms use equal-width bins and a common "
                  "density scale. The dashed line marks uniform density. Near-nominal aggregate coverage "
                  "does not establish calibration across nutrient levels.", 418)
    report.figure("fig8_residual_qq", "<b>Figure 4.</b> Seed-1 standardized test residuals, calculated as "
                  "(observed log chlorophyll-a − fitted mean) / predicted SD. The reference line is y = x.", 418)
    p(f"The standardized residual skewness was {f(primary[0],'skewness',3)} (Model 0) and "
      f"{f(primary[1],'skewness',3)} (Model 1). Both showed left asymmetry on this split, with a "
      "smaller magnitude for Model 1. Skewness and Q–Q plots are descriptive. Alternative response "
      "distributions were outside the scope of the comparison.")
    p("Scope and reproducibility", "section")
    p("Random splits assess prediction within this one survey and can place nearby lakes in both partitions. "
      "Spatial effects, lake depth, light and within-lake variability were outside the model. Survey "
      "weights were unused, and reference lakes were included. The results support a within-sample "
      "comparison of predictive methods. Transfer to later years, new regions or a national lake "
      "population remains untested. The examined concentrations are analytical thresholds.")
    p(f"The selected scale basis converged on seed 1 (maximum absolute gradient "
      f"{f(diag['Model 1'],'max_abs_gradient',6)}). The reconstructed default-basis fit returned "
      f"{f(old,'log_score')} but ended with optimizer step failure. That score is excluded from "
      f"comparisons of converged fits. The analysis ran in R {r_version} with mgcv {mgcv_version}.")
    p(f'<b>Sources.</b> <link href="{EPA}" color="#11685F">US EPA NLA 2007 data</link> '
      f'and <link href="{METADATA}" color="#11685F">Trophic Condition Estimate dictionary</link>. '
      f'<link href="{GAULSS}" color="#11685F">mgcv Gaussian location-scale documentation</link>. '
      f'<link href="{PAPER}" color="#11685F">Gneiting and Raftery (2007), Strictly Proper Scoring Rules, Prediction, and Estimation</link>.', "caption")
    report.write()


def build_readme():
    metric_rows = "\n".join(
        "| " + " | ".join([row["model"], *(f(row, key) for key in CHECKS)]) + " |" for row in primary
    )
    repeat_rows = "\n".join(
        f"| {label} | {delta('Model 0', key)} | {wins('Model 0', key)}/{converged} |"
        for key, label in (("log_score", "Log score"), ("crps", "CRPS"), ("brier10", "Brier > 10 µg/L"),
                           ("brier50", "Brier > 50 µg/L"))
    )
    content = f"""# {TITLE}

Sahar Roshan Ara · Independent research project · December 2026

This study compares two Gaussian generalized additive models for the predictive distribution of lake chlorophyll-a conditional on concurrent nutrient measurements. Model 0 has a smooth mean and constant log-scale standard deviation. Model 1 estimates smooth mean and logb-linked scale predictors from natural-log total phosphorus and total nitrogen using `mgcv::gaulss()`. The scale smooths have basis dimension `k = 4`. The original fitting criteria were retained (GCV for Model 0, REML for Model 1). A separate REML baseline checks sensitivity to that difference.

## Source and analytical sample

The package contains the supplied EPA NLA 2007 Trophic Condition Estimate CSV in `../ORIGINAL_FILES/`. Its uploaded filename ends in ` (2).csv`. The file has {clean['raw_rows']:,} rows and {clean['raw_columns']} columns. The {clean['visit2_rows']} second visits each match a first visit. Visit 1 is the chemistry and chlorophyll-a index visit. Five first visits lacked chlorophyll-a, leaving {clean['analytical_lakes']:,} lakes ({clean['probability_lakes']:,} probability and {clean['reference_lakes']} reference lakes). All retained TP, TN and chlorophyll-a values are positive and measured in µg/L according to EPA's dictionary. No unit conversion, imputation or predictor standardization was used. The unweighted models use natural logarithms.

- [EPA NARS data index]({EPA})
- [Trophic Condition Estimate variable dictionary]({METADATA})

## Reproduced findings

Seed 1 assigned {int(study['training_n'])} training and {n} test lakes. Log score is negative log predictive density. It and CRPS evaluate the distribution of natural-log chlorophyll-a. Brier scores compare upper-tail probabilities with observed exceedance of the indicated original-scale concentration. Lower losses are better. Coverage targets 0.90.

| Model | Log score | CRPS | 90% coverage | Brier > 10 µg/L | Brier > 50 µg/L |
|---|---:|---:|---:|---:|---:|
{metric_rows}

The test set contained {primary[0]['events10']} exceedances of 10 µg/L ({rate(primary[0]['events10'])}) and {primary[0]['events50']} of 50 µg/L ({rate(primary[0]['events50'])}). The table below summarizes the {converged} additional paired splits (seeds 101–150). Both primary models converged in every split.

| Loss | Mean reduction (Model 0 minus Model 1) | Splits favoring Model 1 |
|---|---:|---:|
{repeat_rows}

The lower threshold gained modestly. At 50 µg/L, the differences were mixed across splits and the mean reduction was near zero. With the REML baseline, Model 1 had lower log score in {wins('Model 0 REML','log_score')}/{converged} splits and lower CRPS in {wins('Model 0 REML','crps')}/{converged}. Split results are descriptive because the same lakes recur across splits.

On the seed-1 holdout, standardized residual skewness was {f(primary[0],'skewness',3)} and {f(primary[1],'skewness',3)} for Models 0 and 1, respectively. Q–Q plots and skewness describe departures from the assumed Gaussian shape. This is not a formal test of conditional residual normality. The default-basis reconstruction scored {f(old,'log_score')} after the optimizer reported step failure. The selected `k = 4` fit converged and scored {f(primary[1],'log_score')}.

## Reproduce the analysis

Extract the ZIP with its folder structure intact. From the extracted project directory, run these commands. R {r_version} and mgcv {mgcv_version} were used for the archived results. For close numerical agreement, use those versions and a single-threaded BLAS where available. An existing R installation may already provide mgcv. Otherwise install it once in R with `install.packages("mgcv")`; CRAN's archive provides the tested version if needed.

```sh
cd FINAL_FILES
Rscript --vanilla clean_real_FINAL.R
Rscript --vanilla analysis_final_FINAL.R
```

The scripts regenerate `lakes_real_FINAL.csv`, `results_FINAL.txt`, R figures and supplementary tables in place. No internet connection is needed once R and mgcv are available. The original random number generator settings are made explicit in the script. The supplied results are retained in `../ORIGINAL_FILES/`; `supplement/original_replay_results_FINAL.txt` records a replay of the original scripts. `supplement/session_info_FINAL.txt` records the package versions, platform and numerical libraries. Metric precision and convergence can vary across R and BLAS versions.

To recheck the metrics independently and regenerate the PDF and this README, run these optional steps from `FINAL_FILES/`. Use a Python environment containing NumPy, SciPy and ReportLab (versions are in `requirements_FINAL.txt`).

```sh
python verify_scores_FINAL.py
python regenerate_report_FINAL.py
```

## Outputs

- [Research report]({PDF}) and [full numerical results](results_FINAL.txt).
- `figures/` contains eight plots, including the held-out PIT and Q–Q diagnostics, predicted dispersion, exceedance curves and a prediction band at median training TN.
- `supplement/` contains data exclusions and counts, per-split scores and convergence, the REML sensitivity results, held-out forecasts, inputs to the plotted slices and independent verification.
- [Technical audit](../AUDIT_REPORT/technical_audit_FINAL.md) records changes, verification and remaining limitations.

## Scope

Random within-survey splits measure predictive performance on held-out sites drawn from this dataset. The results concern one survey year and one concurrent sample per lake. Survey weights, spatial effects and repeated measurements were outside the fitted models. Conditional spread can reflect omitted predictors, heterogeneity and measurement error. It does not establish a nutrient effect on within-lake variability. Prediction intervals are plug-in intervals and omit parameter uncertainty. Nutrient slices inside the training hull can still have sparse joint support.
"""
    (HERE / "README_FINAL.md").write_text(content, encoding="utf-8")


if __name__ == "__main__":
    build_report()
    build_readme()
