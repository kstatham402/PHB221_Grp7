"""Q3: logistic regression for prematurity in OpenIntro ncbirths.
"""

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog, minimize
from scipy.special import expit
from scipy.stats import chi2, norm
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedKFold

DATA_URL = (
    "https://raw.githubusercontent.com/vincentarelbundock/"
    "Rdatasets/master/csv/openintro/ncbirths.csv"
)
COMPARISONS = {
    "smoker": "Smoking vs nonsmoking",
    "age_5y": "Maternal age (+5 years)",
    "not_married": "Not married vs married",
    "not_white": "Not white vs white (dataset categories)",
    "male": "Male vs female",
    "gain_10lb": "Total gestational weight gain (+10 lb)",
}
MODEL_NAMES = ["M1 expanded", "M1 refit", "M2 with gain"]


def design(data, terms):
    predictors = data[terms].to_numpy(dtype=float)
    return np.column_stack([np.ones(len(data)), predictors])


def fit_logit(x, y):
    """Maximum likelihood fit with analytic gradient and information matrix."""
    def loss(beta):
        eta = x @ beta
        return np.sum(np.logaddexp(0, eta) - y * eta)

    def gradient(beta):
        return x.T @ (expit(x @ beta) - y)

    def information(beta):
        w = expit(x @ beta) * expit(-(x @ beta))
        return x.T @ (w[:, None] * x)

    fit = minimize(loss, np.zeros(x.shape[1]), jac=gradient, hess=information,
                   method="trust-exact", options={"gtol": 1e-7})
    score_max = np.max(np.abs(gradient(fit.x)))
    if score_max > 1e-5 or not np.isfinite(fit.fun):
        raise RuntimeError(f"Logistic fit failed: {fit.message}, max score={score_max}")
    return fit.x, np.linalg.inv(information(fit.x)), -fit.fun, score_max


def check_separation(x, y):
    """Test whether all signed margins can be nonnegative and any positive."""
    margins = (2 * y - 1)[:, None] * x
    constraints = np.vstack([-margins, -margins.sum(axis=0)])
    limits = np.r_[np.zeros(len(y)), -1.0]
    result = linprog(np.zeros(x.shape[1]), A_ub=constraints, b_ub=limits,
                     bounds=[(None, None)] * x.shape[1], method="highs")
    if result.status not in (0, 2):
        raise RuntimeError(f"Separation check inconclusive: {result.message}")
    return result.status == 0


def fit_and_report(label, data, terms):
    x, y = design(data, terms), data["preterm"].to_numpy()
    separated = check_separation(x, y)
    if separated:
        raise RuntimeError(f"{label}: separation detected. Consider bias reduction.")
    beta, covariance, ll, score_max = fit_logit(x, y)
    se = np.sqrt(np.diag(covariance))
    z95 = norm.ppf(0.975)
    table = pd.DataFrame({
        "OR": np.exp(beta),
        "CI_low": np.exp(beta - z95 * se),
        "CI_high": np.exp(beta + z95 * se),
        "p_Wald": 2 * norm.sf(np.abs(beta / se)),
    }, index=["intercept", *terms])
    probs = expit(x @ beta)
    w = probs * (1 - probs)
    leverage = w * np.einsum("ij,jk,ik->i", x, covariance, x)
    pearson = (y - probs) / np.sqrt(w)
    cooks = pearson**2 * leverage / (x.shape[1] * (1 - leverage)**2)
    influence = pd.DataFrame({"csv_row": data["csv_row"], "cooks_approx": cooks})
    print(f"\n{label}: n={len(y)}, events={y.sum()}, logLik={ll:.4f}, "
          f"AIC={2*x.shape[1]-2*ll:.3f}")
    print(table.to_string(float_format=lambda a: f"{a:.4f}"))
    print(f"Separation: {separated}; max absolute score: {score_max:.2e}")
    print(f"Fitted probabilities: {probs.min():.4f} to {probs.max():.4f}")
    print("Highest approximate Cook distances:")
    print(influence.nlargest(3, "cooks_approx").to_string(index=False))
    return ll, table


def likelihood_ratio(ll_small, ll_large, df):
    statistic = max(0, 2 * (ll_large - ll_small))
    return statistic, chi2.sf(statistic, df)


def validate_prediction(data, terms, label):
    x, y = design(data, terms), data["preterm"].to_numpy()
    predictions, baseline = np.empty(len(y)), np.empty(len(y))
    folds = StratifiedKFold(n_splits=5, shuffle=True, random_state=2026)
    for train, test in folds.split(x, y):
        if check_separation(x[train], y[train]):
            raise RuntimeError(f"{label}: separation in a training fold")
        beta, *_ = fit_logit(x[train], y[train])
        predictions[test] = expit(x[test] @ beta)
        baseline[test] = y[train].mean()
    metrics = {"AUC": roc_auc_score(y, predictions),
               "Brier score": brier_score_loss(y, predictions),
               "Baseline Brier": brier_score_loss(y, baseline)}
    print(f"\n{label}, 5-fold out-of-fold: " +
          ", ".join(f"{k}={v:.6f}" for k, v in metrics.items()))
    calibration = pd.DataFrame({"predicted": predictions, "observed": y})
    calibration["group"] = pd.qcut(predictions, 5, duplicates="drop")
    summary = calibration.groupby("group", observed=True).agg(
        n=("observed", "size"), mean_probability=("predicted", "mean"),
        event_rate=("observed", "mean")
    )
    print(summary.to_string(float_format=lambda a: f"{a:.3f}"))
    return summary, metrics


def wilson(rates, totals):
    z = norm.ppf(0.975)
    denominator = 1 + z**2 / totals
    center = (rates + z**2 / (2 * totals)) / denominator
    half = z * np.sqrt(rates * (1 - rates) / totals + z**2 / (4 * totals**2)) / denominator
    return np.vstack([rates - (center - half), center + half - rates])


def add_rate_intervals(table, rate_column):
    rates = table[rate_column].to_numpy()
    lower, upper = wilson(rates, table["N"].to_numpy())
    return table.assign(CI_low=rates - lower, CI_high=rates + upper)


def save_workbook(directory, primary_data, common_data, odds_tables, calibration_tables,
                  model_summary, tests, gain_by_outcome):
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter

    odds = []
    for name, sample, table in zip(MODEL_NAMES, [primary_data, common_data, common_data], odds_tables):
        rows = table.drop(index="intercept").rename(index=COMPARISONS)
        rows.index.name = "Comparison"
        odds.append(rows.reset_index().assign(
            Model=name, N=len(sample), Events=int(sample["preterm"].sum())
        ))
    odds = pd.concat(odds, ignore_index=True)[
        ["Model", "Comparison", "N", "Events", "OR", "CI_low", "CI_high", "p_Wald"]]

    rates = primary_data.groupby("smoker")["preterm"].agg(Events="sum", N="size")
    rates.index = rates.index.map({0: "Nonsmoker", 1: "Smoker"})
    rates.index.name = "Smoking group"
    rates["Events"] = rates["Events"].astype(int)
    rates = add_rate_intervals(rates.assign(Rate=rates["Events"] / rates["N"]), "Rate").reset_index()

    bins = []
    for name, table in zip(MODEL_NAMES, calibration_tables):
        rows = table.reset_index(drop=True).rename(columns={"n": "N"})
        rows = rows.assign(Model=name, Group=np.arange(1, len(rows) + 1),
                           Events=(rows["event_rate"] * rows["N"]).round().astype(int))
        bins.append(add_rate_intervals(rows, "event_rate"))
    bins = pd.concat(bins, ignore_index=True)[
        ["Model", "Group", "N", "Events", "mean_probability", "event_rate", "CI_low", "CI_high"]]

    output = directory / "q3_results.xlsx"
    notes = pd.DataFrame({"Item": ["CV", "Baseline Brier", "AIC", "Tests", "M2", "Race category"],
                          "Interpretation": [
        "Stratified five-fold out-of-fold predictions (seed 2026). M1 refit and M2 share identical folds.",
        "Each held-out record receives the event rate calculated in its training fold.",
        "Compare AIC only for models fitted to identical records, e.g. M1 refit and M2.",
        "Nested likelihood ratio tests. The age check adds a squared centered age term to expanded M1.",
        "Shorter pregnancies have less time to accumulate weight. M2 is descriptive, not an early prediction model.",
        "whitemom is a coarse source category. Its coefficient describes a conditional association.",
    ]})
    with pd.ExcelWriter(output, engine="openpyxl") as writer:
        for name, table, percent_columns in [
            ("Model summary", model_summary, ()),
            ("Likelihood ratio tests", tests, ()),
            ("Adjusted OR", odds, ()),
            ("Observed rates", rates, ("Rate", "CI_low", "CI_high")),
            ("CV calibration", bins, ("mean_probability", "event_rate", "CI_low", "CI_high")),
            ("Gain by outcome", gain_by_outcome, ()),
            ("Notes", notes, ()),
        ]:
            table.to_excel(writer, sheet_name=name, index=False)
            sheet = writer.sheets[name]
            sheet.freeze_panes = "A2"
            sheet.auto_filter.ref = sheet.dimensions
            for i, column in enumerate(table.columns, 1):
                header = sheet.cell(1, i)
                header.fill = PatternFill("solid", fgColor="225B73")
                header.font = Font(bold=True, color="FFFFFF")
                width = max([len(column), *(len(value) for value in table[column] if isinstance(value, str))])
                sheet.column_dimensions[get_column_letter(i)].width = max(12, width + 3)
                if column in percent_columns:
                    number_format = "0.0%"
                elif column in {"p_Wald", "p-value"}:
                    number_format = "0.000E+00"
                elif column in {"AUC", "Brier score", "Baseline Brier", "Log likelihood"}:
                    number_format = "0.0000"
                elif column in {"AIC", "LR chi-square"}:
                    number_format = "0.00"
                elif column in {"OR", "CI_low", "CI_high"}:
                    number_format = "0.000"
                else:
                    continue
                for row in range(2, sheet.max_row + 1):
                    sheet.cell(row, i).number_format = number_format
    print(f"Saved {output}")


def save_plots(directory, main_data, common_n, odds_tables, calibration_tables):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    directory.mkdir(parents=True, exist_ok=True)
    colors = ["#165A84", "#617180", "#9A4723"]

    def save(fig, filename):
        output = directory / filename
        fig.savefig(output, dpi=300, facecolor="white")
        plt.close(fig)
        print(f"Saved {output}")

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "bold"})

    observed = main_data.groupby("smoker")["preterm"].agg(["sum", "size"])
    events = observed["sum"].to_numpy(dtype=int)
    totals = observed["size"].to_numpy()
    rates = events / totals
    fig, ax = plt.subplots(figsize=(6.8, 4.0), layout="constrained")
    ax.errorbar([0, 1], rates, yerr=wilson(rates, totals), fmt="o", ms=8,
                color=colors[0], capsize=5, zorder=3)
    ax.set_xticks([0, 1], [f"{name}\n{event}/{total} preterm"
                           for name, event, total in zip(["Nonsmoker", "Smoker"], events, totals)])
    ax.set(xlim=(-0.55, 1.55), ylim=(0, max(0.25, 1.08 * max(rates + wilson(rates, totals)[1]))),
           ylabel="Observed preterm birth rate")
    ax.set_title("Observed preterm birth rate by smoking status", loc="left", pad=27)
    ax.text(0, 1.025, "Unadjusted rates with 95% Wilson intervals",
            transform=ax.transAxes, color="#475569")
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="y", alpha=0.2)
    save(fig, "q3_observed_preterm.png")

    fig, ax = plt.subplots(figsize=(9.6, 6.1), layout="constrained")
    terms = list(COMPARISONS)
    term_positions = {term: len(terms) - 1 - i for i, term in enumerate(terms)}
    model_labels = [f"M1 expanded (n = {len(main_data)})",
                    f"M1 refit (n = {common_n})", f"M2 with gain (n = {common_n})"]
    for table, label, color, marker, offset in zip(
        odds_tables, model_labels, colors, ["o", "s", "D"], [0.20, 0, -0.20]
    ):
        for term in terms:
            if term not in table.index:
                continue
            est, lo, hi = table.loc[term, ["OR", "CI_low", "CI_high"]]
            ax.errorbar(est, term_positions[term] + offset,
                        xerr=[[est - lo], [hi - est]], fmt=marker, color=color,
                        capsize=3, label=label if term == "smoker" else None)
    ax.axvline(1, color="#64748b", linestyle="--", linewidth=1)
    ax.set_xscale("log")
    ax.set_xticks([0.5, 0.75, 1, 1.5, 2], ["0.5", "0.75", "1", "1.5", "2"])
    ax.minorticks_off()
    lower = min(table.loc[table.index.intersection(terms), "CI_low"].min() for table in odds_tables)
    upper = max(table.loc[table.index.intersection(terms), "CI_high"].max() for table in odds_tables)
    ax.set(xlim=(min(0.49, lower * 0.93), max(2.08, upper * 1.07)),
           ylim=(-0.55, len(terms) - 0.45),
           xlabel="Adjusted odds ratio (log scale) with 95% Wald intervals")
    ax.set_yticks(list(term_positions.values()), [COMPARISONS[term] for term in terms])
    ax.set_title("Adjusted associations with preterm birth", loc="left", pad=34)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.005), ncol=3, frameon=False,
              fontsize=8, borderaxespad=0)
    ax.grid(axis="x", alpha=0.2)
    save(fig, "q3_adjusted_odds_ratios.png")

    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.7), sharex=True, sharey=True,
                             layout="constrained")
    fig.suptitle("Calibration of out-of-fold preterm birth probabilities",
                 x=0.03, ha="left", weight="bold")
    bound = max(0.35, 1.04 * max(
        max(table["mean_probability"].max(),
            (table["event_rate"].to_numpy() +
             wilson(table["event_rate"].to_numpy(), table["n"].to_numpy())[1]).max())
        for table in calibration_tables))
    for ax, table, label, color in zip(axes, calibration_tables,
                                      model_labels[1:], [colors[0], colors[2]]):
        y = table["event_rate"].to_numpy()
        intervals = wilson(y, table["n"].to_numpy())
        ax.plot([0, bound], [0, bound], "--", lw=1, color="#64748b", label="Perfect calibration")
        ax.errorbar(table["mean_probability"], y, yerr=intervals, fmt="o",
                    color=color, capsize=3, label="Observed rate (95% CI)")
        ax.set(xlim=(0, bound), ylim=(0, bound), xlabel="Mean predicted probability")
        ax.set_title(label, loc="left", fontsize=10)
        ax.set_aspect("equal")
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.set_xticks(np.arange(0, bound + 0.001, 0.10))
        ax.set_yticks(np.arange(0, bound + 0.001, 0.10))
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("Observed preterm birth rate")
    axes[1].legend(loc="upper left", frameon=False, fontsize=8)
    save(fig, "q3_cv_calibration.png")


def main(path, output_dir):
    data = pd.read_csv(path)
    data["csv_row"] = np.arange(1, len(data) + 1)  # 1 = first data record
    for source, target, mapping in [
        ("premie", "preterm", {"full term": 0, "premie": 1}),
        ("habit", "smoker", {"nonsmoker": 0, "smoker": 1}),
        ("marital", "not_married", {"married": 0, "not married": 1}),
        ("whitemom", "not_white", {"white": 0, "not white": 1}),
        ("gender", "male", {"female": 0, "male": 1}),
    ]:
        unexpected = set(data[source].dropna().unique()) - mapping.keys()
        if unexpected:
            raise ValueError(f"Unexpected {source} labels: {unexpected}")
        data[target] = data[source].map(mapping)
    both = data[["preterm", "weeks"]].dropna()
    if not (both["preterm"] == (both["weeks"] < 37)).all():
        warnings.warn("Some premie labels disagree with weeks < 37.")
    print(f"Rows: {len(data)}. Definition check used {len(both)} observed pairs.")
    fields = ["premie", "habit", "mage", "marital", "whitemom", "gender", "gained"]
    print("Missing counts:", data[fields].isna().sum().to_dict())
    # Center maternal age for interpretation and scale both continuous terms.
    data["age_5y"] = (data["mage"] - 25) / 5
    data["gain_10lb"] = (data["gained"] - 30) / 10
    main_terms = ["smoker", "age_5y", "not_married", "not_white", "male"]
    plus_terms = [*main_terms, "gain_10lb"]
    main_data = data.dropna(subset=["preterm", *main_terms]).copy()
    common = data.dropna(subset=["preterm", *plus_terms]).copy()
    print("\nCounts for the primary model (rows=smoker, columns=preterm):")
    print(pd.crosstab(main_data["smoker"], main_data["preterm"]))
    ll_primary, primary_or = fit_and_report("M1: expanded model, all eligible rows", main_data, main_terms)
    ll1, common_or = fit_and_report("M1: refit on M2 rows", common, main_terms)
    ll2, plus_or = fit_and_report("M2: add total gestational weight gain", common, plus_terms)
    lr, p = likelihood_ratio(ll1, ll2, 1)
    print(f"\nAdd gain on identical rows: LR chi2(1)={lr:.4f}, p={p:.4g}")
    tests = [["Add total gain: M1 refit vs M2", len(common), 1, lr, p, "Completed"]]
    # One simple exploratory check of maternal age on the logit scale.
    age_check = main_data.assign(age_sq=main_data["age_5y"] ** 2)
    y = age_check["preterm"].to_numpy()
    x1 = design(age_check, [*main_terms, "age_sq"])
    if check_separation(x1, y):
        print("Quadratic age check: separation detected.")
        tests.append(["Add age squared to expanded M1", len(main_data), 1, None, None, "Separation detected"])
    else:
        lr, p = likelihood_ratio(ll_primary, fit_logit(x1, y)[2], 1)
        print(f"Quadratic age check: LR chi2(1)={lr:.4f}, p={p:.4g}")
        tests.append(["Add age squared to expanded M1", len(main_data), 1, lr, p, "Completed"])
    tests = pd.DataFrame(tests, columns=["Comparison", "N", "df", "LR chi-square", "p-value", "Status"])
    summary_rows, calibration_tables = [], []
    for label, sample, terms, ll in zip(MODEL_NAMES, [main_data, common, common],
                                         [main_terms, main_terms, plus_terms], [ll_primary, ll1, ll2]):
        cal, metrics = validate_prediction(sample, terms, label)
        calibration_tables.append(cal)
        summary_rows.append({"Model": label, "N": len(sample), "Events": int(sample["preterm"].sum()),
                             "Log likelihood": ll, "AIC": 2 * (len(terms) + 1) - 2 * ll, **metrics})
    model_summary = pd.DataFrame(summary_rows)
    # Descriptive check of exposure time; weeks does not enter the logistic design.
    gain_by_outcome = common.groupby("preterm").agg(
        N=("gained", "size"), median_weeks=("weeks", "median"),
        median_gain_lb=("gained", "median"),
        gain_Q1_lb=("gained", lambda x: x.quantile(0.25)),
        gain_Q3_lb=("gained", lambda x: x.quantile(0.75)),
    ).rename(index={0: "Full term", 1: "Preterm"}).rename_axis("Outcome").reset_index()
    print("\nGestational duration and total gain on M2 rows:")
    print(gain_by_outcome.to_string(index=False))
    output_dir.mkdir(parents=True, exist_ok=True)
    odds_tables = [primary_or, common_or, plus_or]
    save_workbook(output_dir, main_data, common, odds_tables, calibration_tables,
                  model_summary, tests, gain_by_outcome)
    save_plots(output_dir, main_data, len(common), odds_tables, calibration_tables[1:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Q3: logistic regression for prematurity in OpenIntro ncbirths."
    )
    parser.add_argument("csv", nargs="?", default=DATA_URL,
                        help="CSV URL or local path (default: Rdatasets mirror)")
    parser.add_argument("--output-dir", "--plots-dir", type=Path,
                        default=Path(__file__).resolve().parent,
                        help="Save the Excel workbook and PNGs here (default: script directory)")
    args = parser.parse_args()
    main(args.csv, args.output_dir)
