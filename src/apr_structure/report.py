"""Reports are generated from result tables, with incomplete coverage visible."""

import html
import os
import numpy as np
import pandas as pd


def markdown_table(rows, columns):
    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |",
    ]
    for row in rows:
        values = []
        for column in columns:
            value = row.get(column)
            if value is None or isinstance(value, float) and not np.isfinite(value):
                value = "NA"
            elif isinstance(value, float):
                value = f"{value:.4g}"
            values.append(str(value).replace("|", "/"))
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines) + "\n"


def make_report(cfg, structures, calls, out):
    os.environ.setdefault("MPLCONFIGDIR", str(out / ".mplcache"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .analysis import profile

    summary = pd.read_csv(out / "apr_summary.tsv", sep="\t")
    stats = pd.read_csv(out / "null_tests.tsv", sep="\t")
    figures = out / "figures"
    figures.mkdir(exist_ok=True)
    text = [
        "# " + cfg.get("name", "APR structural analysis"),
        "",
        "This report measures supplied predictions; it does not establish amyloid formation. Canonical sequence coordinates are 1-based and inclusive.",
        "",
    ]
    text += [
        "## Supplied APRs",
        "",
        markdown_table(calls, ["protein", "start", "end", "sequence", "confidence"]),
    ]
    text += [
        "## Native-context accessibility",
        "",
        "One row represents one structure after averaging dependent chains at each position. Partial means use only positions eligible in every chain; they are not full-window estimates. Predicted monomers are reported separately from experimental assemblies.",
        "",
        markdown_table(
            summary[summary.apr_id != "ALL_CALLED"].to_dict("records"),
            [
                "protein",
                "apr_id",
                "source",
                "eligible_coverage",
                "mean_RSA_native_observed",
                "mean_delta_sasa_assembly",
                "mean_delta_sasa_ligand",
                "measurement_status",
            ],
        ),
    ]
    text += [
        "## Primary burial tests",
        "",
        "The configured primary metric is "
        + cfg.get("statistics", {}).get("primary", "AA_standardized_RSA")
        + ". All tests use a chain-averaged profile. Exact valid shifts retain each window length; windows cannot wrap across sequence termini. BH families separate experimental/predicted structures and global/window tests. A failed coverage requirement gives no p-value. Additional diagnostics are in null_tests.tsv.",
        "",
        markdown_table(
            stats[stats.inferential_role == "primary"].to_dict("records"),
            [
                "protein",
                "apr_id",
                "status",
                "observed",
                "n_unique_valid_masks",
                "p_lower",
                "q_BH",
            ],
        ),
    ]
    partial = summary[
        (summary.apr_id != "ALL_CALLED") & (summary.measurement_status != "complete")
    ]
    text += ["## Coverage and interpretation", ""]
    if len(partial):
        text += [
            markdown_table(
                partial.to_dict("records"),
                [
                    "protein",
                    "apr_id",
                    "missing_or_ineligible_positions",
                    "eligible_coverage",
                ],
            )
        ]
    unavailable = stats[
        (stats.inferential_role == "primary") & (stats.status != "computed")
    ]
    if len(unavailable):
        text += [
            "AA-standardized tests can also lack values for rare amino-acid types even where coordinates exist. The configured minimum count and zero-variance rule are not relaxed after seeing APRs. See missing_positions in null_tests.tsv.",
            "",
        ]
    text += [
        "- SASA and ligand occlusion are frozen-coordinate measurements, not relaxed apo/monomer simulations.",
        "- Four chains in a tetramer are dependent observations. Homologues and yeast paralogues are not independent biological replicates.",
        "- A backbone H-bond proxy and a DSSP edge candidate do not prove exposed amyloid-forming beta edges.",
        "- Missing annotations, missing atoms and unavailable oligomer states remain missing; projected homologous windows are not new APR predictions.",
        "- Composition sampling preserves residue counts but not contiguous blocks. It is a sensitivity analysis, not an equivalent null for sequence windows.",
        "",
    ]
    text.extend("- " + note for note in cfg.get("interpretation_notes", []))
    text.append("")
    for structure in structures:
        sid = structure["spec"]["id"]
        pid = structure["spec"]["protein"]
        p = profile(structure)
        fig, axes = plt.subplots(
            2, 1, figsize=(12, 6), sharex=True, layout="constrained"
        )
        for column, label, color in [
            ("rsa_monomer", "Isolated chain", "#d47724"),
            ("rsa_assembly", "Assembly", "#28678b"),
            ("rsa_assembly_ligand", "Assembly + retained ligand", "#538d49"),
        ]:
            if p[column].notna().any():
                axes[0].plot(p.index, p[column], lw=0.8, label=label, color=color)
        for call in calls:
            if call["protein"] == pid:
                for ax in axes:
                    ax.axvspan(
                        call["start"] - 0.5,
                        call["end"] + 0.5,
                        color="#ae3568",
                        alpha=0.16,
                    )
                axes[0].text(
                    (call["start"] + call["end"]) / 2,
                    1.03,
                    f"{call['start']}–{call['end']}",
                    rotation=60,
                    fontsize=7,
                    ha="left",
                )
        axes[0].set(ylabel="Total-residue RSA", ylim=(0, 1.18))
        axes[0].legend(fontsize=8)
        if p.delta_sasa_assembly.notna().any():
            axes[1].plot(p.index, p.delta_sasa_assembly, color="#814763", lw=0.9)
            axes[1].set_ylabel("Assembly burial (Å²/residue)")
        else:
            axes[1].text(
                0.5,
                0.5,
                "No validated assembly in this input",
                transform=axes[1].transAxes,
                ha="center",
            )
            axes[1].set_yticks([])
        axes[1].set_xlabel("Canonical reference position")
        fig.suptitle(f"{pid} / {sid}: supplied APRs shaded; gaps remain missing")
        fig.savefig(figures / f"{sid}_profiles.png", dpi=180)
        fig.savefig(figures / f"{sid}_profiles.svg")
        plt.close(fig)
        text += [
            f"## {pid}: {sid}",
            "",
            f"![APR accessibility](figures/{sid}_profiles.png)",
            "",
        ]
    text += [
        "## Output guide",
        "",
        "- validated_aprs.tsv: imported calls, original class/tools, peptide and source hashes.",
        "- apr_summary.tsv / chain_metrics.tsv: structure-level measurements and dependent-chain diagnostics.",
        "- null_tests.tsv / nulls/: test statuses, effect sizes, p/q values and actual null draws.",
        "- apr_contact_pairs.tsv / apr_backbone_hbonds.tsv / apr_ligand_contacts.tsv: observed interaction records involving APRs.",
        "- strand_overlap.tsv: APR intersections with DSSP strands and edge candidates, separated by context.",
        "- homologous_groups.tsv / homologous_group_metrics.tsv: exact MSA projections with called_here and native_called_fraction.",
        "- pymol/: per-structure JSON, PML, command examples, sessions and images after rendering.",
        "- run_manifest.json: source hashes, software versions, settings and completion status.",
        "",
    ]
    (out / "REPORT.md").write_text("\n".join(text))
    cards = []
    for file in sorted(figures.glob("*.png")):
        cards.append(
            f'<figure><img src="figures/{file.name}"><figcaption>{html.escape(file.stem)}</figcaption></figure>'
        )
    for file in sorted((out / "pymol/figures").glob("*.png")):
        cards.append(
            f'<figure><img src="pymol/figures/{file.name}"><figcaption>{html.escape(file.stem)}</figcaption></figure>'
        )
    (out / "GALLERY.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>APR structural analysis</title><style>body{font:16px system-ui;margin:30px;background:#f4f6f8;color:#203040}main{max-width:1500px;margin:auto}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(440px,1fr));gap:20px}figure{margin:0;padding:16px;background:white;border-radius:12px}img{width:100%}figcaption{padding:8px}</style><main><h1>'
        + html.escape(cfg.get("name", "APR structural analysis"))
        + '</h1><p>Predicted APRs are supplied inputs, not experimentally established amyloid cores. RSA colours: blue 0, white 0.5, red 1; grey marks ineligible residues. Interface red denotes burial, not an APR. See REPORT.md for numbers and limitations.</p><div class="grid">'
        + "".join(cards)
        + "</div></main></html>"
    )
