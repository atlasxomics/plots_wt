new_data_signal()

if adata_g is None:
  w_text_output(content="   ")
  exit()

wf_results_signal()
if not wf_results_signal.sample() or not compare_results:
  w_text_output(content="   ")
  submit_widget_state()
  exit()

w_text_output(content="## Differential Gene Expression")

cr_summary = compare_results.get("summary", {}) or {}
cr_all = compare_results["all_genes"]
cr_method = str(cr_all["method"].iloc[0]) if len(cr_all) else cr_summary.get("method", "")
cr_exploratory = cr_method.lower() != "pydeseq2"
cr_groupings = cr_summary.get("groupings", {}) or {}
cr_labels = {
  "GroupA": f"GroupA ({cr_groupings['groupA_label']})" if cr_groupings.get("groupA_label") else "GroupA",
  "GroupB": f"GroupB ({cr_groupings['groupB_label']})" if cr_groupings.get("groupB_label") else "GroupB",
}

# Method banner: exploratory results must never look like PyDESeq2 results.
if cr_exploratory:
  w_text_output(
    content=(
      "### EXPLORATORY RESULTS: cell-level Wilcoxon test\n"
      + cr_summary.get(
        "warning",
        "At least one group has fewer than 2 samples, so no replicate-aware "
        "test was possible. P-values ignore sample-to-sample variation and "
        "are overconfident."
      )
      + f"\n\nSamples per group: A = {cr_summary.get('n_samples_A', '?')}, "
      f"B = {cr_summary.get('n_samples_B', '?')}."
    ),
    appearance={"message_box": "danger"}
  )
else:
  w_text_output(
    content=(
      "**Method:** PyDESeq2 on pseudobulk counts (Wald test, BH-adjusted"
      + (", shrunk log2FC" if cr_summary.get("lfc_shrinkage", True) else "")
      + f"). Samples per group: A = {cr_summary.get('n_samples_A', '?')}, "
      f"B = {cr_summary.get('n_samples_B', '?')}"
      + (f"; design `{cr_summary['design']}`" if cr_summary.get("design") else "")
      + "."
    ),
    appearance={"message_box": "info"}
  )

if cr_summary.get("notes"):
  w_text_output(
    content="<details><summary><i>Workflow notes</i></summary>\n\n"
    + "\n".join(f"- {n}" for n in cr_summary["notes"])
    + "\n\n</details>"
  )

w_text_output(
  content=(
    f"**{cr_labels['GroupA']}** vs **{cr_labels['GroupB']}**: "
    f"{cr_summary.get('n_cells_A', '?')} vs {cr_summary.get('n_cells_B', '?')} cells; "
    f"{cr_summary.get('n_genes_tested', '?')} genes tested; "
    f"{cr_summary.get('n_up_A', '?')} up in GroupA, {cr_summary.get('n_up_B', '?')} up in GroupB "
    f"(FDR < {cr_summary.get('padj_cutoff', COMPARE_DEFAULTS['padj_cutoff'])}, "
    f"|unshrunk log2FC| >= {cr_summary.get('lfc_cutoff', COMPARE_DEFAULTS['lfc_cutoff'])}).  \n"
    f"Results: `{compare_results['path']}`"
  )
)

cr_group = w_select(
  label="Group",
  default="GroupA",
  options=("GroupA", "GroupB"),
  key="cr_group",
  appearance={"help_text": "Positive log2FC = higher in the selected group."}
)
cr_padj_in = w_text_input(
  label="FDR threshold",
  default=str(cr_summary.get("padj_cutoff", COMPARE_DEFAULTS["padj_cutoff"])),
  key="cr_padj_threshold"
)
cr_lfc_in = w_text_input(
  label="|log2FC| threshold (unshrunk)",
  default=str(cr_summary.get("lfc_cutoff", COMPARE_DEFAULTS["lfc_cutoff"])),
  key="cr_lfc_threshold"
)
cr_rank_options = [
  c for c in ("Log2FC", "Log2FC_unshrunk", "-log10FDR", "MeanDiff", "baseMean")
  if c == "-log10FDR" or (c in cr_all.columns and cr_all[c].notna().any())
]
cr_rankby = w_select(
  label="Rank By",
  default="Log2FC",
  options=tuple(cr_rank_options),
  key="cr_rankby"
)
cr_colorby = w_select(
  label="Color By",
  default="-log10FDR",
  options=tuple(cr_rank_options),
  key="cr_colorby"
)
with w_grid(columns=5, key="cr_controls_grid") as cr_controls_grid:
  cr_controls_grid.add(item=cr_group, col_span=1)
  cr_controls_grid.add(item=cr_padj_in, col_span=1)
  cr_controls_grid.add(item=cr_lfc_in, col_span=1)
  cr_controls_grid.add(item=cr_rankby, col_span=1)
  cr_controls_grid.add(item=cr_colorby, col_span=1)

try:
  cr_padj = float(cr_padj_in.value)
  cr_lfc = float(cr_lfc_in.value)
except (TypeError, ValueError):
  w_text_output(
    content="Thresholds must be numbers.",
    appearance={"message_box": "warning"}
  )
  submit_widget_state()
  exit()

cr_sel_group = cr_group.value or "GroupA"
cr_df = compare_plot_df(cr_all[cr_all["group_name"] == cr_sel_group])
cr_df["Significance"] = compare_significance(cr_df, cr_padj, cr_lfc, cr_sel_group)

cr_vol = compare_volcano(cr_df, cr_padj, cr_lfc, cr_sel_group, cr_labels)
cr_ma = compare_ma(cr_df, cr_padj, cr_lfc, cr_sel_group, cr_labels)
cr_rank = plot_ranked_feature_plotly(
  cr_df.dropna(subset=[cr_rankby.value, cr_colorby.value]),
  y_col=cr_rankby.value,
  label_col="name",
  color_col=cr_colorby.value,
  n_labels=5,
  title=f"Genes ranked by {cr_rankby.value} ({cr_sel_group})",
)

if cr_exploratory:
  for cr_fig in (cr_vol, cr_ma, cr_rank):
    if cr_fig is not None:
      cr_fig.update_layout(title=f"{cr_fig.layout.title.text} (EXPLORATORY: Wilcoxon)")

for cr_fig in (cr_vol, cr_ma, cr_rank):
  if cr_fig is not None:
    cr_fig.update_layout(
      height=600, autosize=True, width=None,
      margin=dict(l=80, r=80, t=60, b=80),
    )

cr_vol_plot = w_plot(source=cr_vol, key="cr_vol_plot")
if cr_ma is not None:
  cr_ma_plot = w_plot(source=cr_ma, key="cr_ma_plot")
  with w_grid(columns=2, key="cr_plot_grid") as cr_plot_grid:
    cr_plot_grid.add(item=cr_vol_plot, col_span=1)
    cr_plot_grid.add(item=cr_ma_plot, col_span=1)
else:
  w_text_output(
    content="No MA plot: exploratory Wilcoxon results have no normalized mean counts (baseMean).",
    appearance={"message_box": "neutral"}
  )
cr_rank_plot = w_plot(source=cr_rank, key="cr_rank_plot")

cr_sig = cr_df[cr_df["Significance"] == cr_sel_group].sort_values("FDR")
w_text_output(
  content=f"### Genes up in {cr_labels[cr_sel_group]}: {len(cr_sig)} at these thresholds"
)
w_table(label="Significant genes", source=cr_sig, key="cr_sig_table")

cr_show_all = w_checkbox(
  label="Display all tested genes",
  key="cr_show_all",
  default=False,
)
if cr_show_all.value:
  w_table(label="All genes", source=cr_df, key="cr_all_table")
