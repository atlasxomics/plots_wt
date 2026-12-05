new_data_signal()

if adata_g is None:
  w_text_output(content="   ")
  exit()

w_text_output(content="""## Set Inputs for Compare Workflow""")

barcodes_signal()
committed_selection = barcodes_signal.sample()
if committed_selection and compare_config_path is not None:

  wf_name = w_text_input(
    key="wf_name",
    label="Output Directory Name",
    default="",
    appearance={
      "help_text": "Results are saved in Latch Data under `compare_outs/<name>`; no spaces or '/'."
    }
  )

  # AnnData file for the workflow: needs raw counts in layers['counts'].
  compare_anndata = compare_counts_file(adata_g, adata_path)
  if compare_anndata is None:
    w_text_output(
      content=(
        "The loaded object has no raw counts (`layers['counts']`) and no "
        "`combined.h5ad` was found next to it. Select the full object "
        "(`combined.h5ad` from optimize_wt) for the workflow."
      ),
      appearance={"message_box": "warning"}
    )
    compare_counts_picker = w_ldata_picker(
      label="AnnData file with raw counts",
      key="compare_counts_picker",
      appearance={"placeholder": "Select combined.h5ad"}
    )
    if compare_counts_picker.value is not None:
      compare_anndata = compare_counts_picker.value
  else:
    w_text_output(
      content=f"Counts will be read from `{compare_anndata.path}`.",
      appearance={"message_box": "neutral"}
    )

  show_workflow_params = w_checkbox(
    key="compare_show_params",
    label="Show optional workflow parameters",
    default=False,
    appearance={
      "description": "Cutoffs, LFC shrinkage, pseudobulk filters and covariates."
    }
  )

  compare_params = dict(COMPARE_DEFAULTS)
  compare_covariates = []
  compare_param_errors = []

  if show_workflow_params.value:
    compare_padj_in = w_text_input(
      key="compare_padj_cutoff",
      label="Adjusted p-value cutoff",
      default=str(COMPARE_DEFAULTS["padj_cutoff"]),
      appearance={"help_text": "Genes with FDR below this are significant."}
    )
    compare_lfc_in = w_text_input(
      key="compare_lfc_cutoff",
      label="|log2 fold change| cutoff",
      default=str(COMPARE_DEFAULTS["lfc_cutoff"]),
      appearance={"help_text": "Applied to the unshrunk fold change."}
    )
    compare_min_cells_in = w_text_input(
      key="compare_min_cells",
      label="Minimum cells per pseudobulk",
      default=str(COMPARE_DEFAULTS["min_cells"]),
      appearance={"help_text": "A sample joins a group only with at least this many cells in it."}
    )
    compare_min_counts_in = w_text_input(
      key="compare_min_gene_counts",
      label="Minimum gene counts",
      default=str(COMPARE_DEFAULTS["min_gene_counts"]),
      appearance={"help_text": "Keep genes with this many counts in at least as many pseudobulks as the smallest group."}
    )
    with w_grid(columns=4, key="compare_params_grid") as compare_params_grid:
      compare_params_grid.add(item=compare_padj_in, col_span=1)
      compare_params_grid.add(item=compare_lfc_in, col_span=1)
      compare_params_grid.add(item=compare_min_cells_in, col_span=1)
      compare_params_grid.add(item=compare_min_counts_in, col_span=1)

    compare_shrink_in = w_checkbox(
      key="compare_lfc_shrink",
      label="Shrink log2 fold changes",
      default=COMPARE_DEFAULTS["lfc_shrink"],
      appearance={"description": "PyDESeq2 lfc_shrink; p-values are unaffected."}
    )
    compare_covariate_options = [
      k for k in get_groupable_obs_keys(adata_g)
      if k not in (COMPARE_SAMPLE_KEY, "cluster")
    ]
    compare_covariates_in = w_multi_select(
      key="compare_covariates",
      label="Covariates",
      options=tuple(compare_covariate_options),
      appearance={
        "help_text": "Optional sample-level columns (e.g. batch) added to the design; ignored when every sample is in both groups (paired design)."
      }
    )
    w_row(items=[compare_shrink_in, compare_covariates_in])

    for compare_param_key, compare_label, compare_widget, compare_cast, compare_min in (
      ("padj_cutoff", "Adjusted p-value cutoff", compare_padj_in, float, 0.0),
      ("lfc_cutoff", "|log2 fold change| cutoff", compare_lfc_in, float, 0.0),
      ("min_cells", "Minimum cells per pseudobulk", compare_min_cells_in, int, 1),
      ("min_gene_counts", "Minimum gene counts", compare_min_counts_in, int, 0),
    ):
      compare_raw = (compare_widget.value or "").strip()
      if len(compare_raw) == 0:
        continue
      try:
        compare_value = compare_cast(compare_raw)
        if compare_value < compare_min or (
          compare_param_key == "padj_cutoff" and compare_value > 1
        ):
          raise ValueError
        compare_params[compare_param_key] = compare_value
      except (TypeError, ValueError):
        compare_param_errors.append(
          f"{compare_label} `{compare_raw}` is not valid; using "
          f"{COMPARE_DEFAULTS[compare_param_key]}."
        )
    compare_params["lfc_shrink"] = bool(compare_shrink_in.value)
    compare_covariates = list(compare_covariates_in.value or [])

  for compare_err in compare_param_errors:
    w_text_output(content=compare_err, appearance={"message_box": "warning"})

  # Preview which test the workflow will run with these settings.
  _, compare_n_a, compare_n_b, compare_method_preview = compare_pseudobulk_preview(
    adata_g,
    compare_filter_mask(adata_g, committed_selection["filters_a"]),
    compare_filter_mask(adata_g, committed_selection["filters_b"]),
    compare_params["min_cells"],
  )
  if compare_method_preview == "pydeseq2":
    w_text_output(
      content=(
        f"PyDESeq2 will run on pseudobulk counts: {compare_n_a} samples in "
        f"Group A and {compare_n_b} in Group B have at least "
        f"{compare_params['min_cells']} cells."
      ),
      appearance={"message_box": "info"}
    )
  else:
    w_text_output(
      content=(
        f"**Exploratory test.** Only {compare_n_a} sample(s) in Group A and "
        f"{compare_n_b} in Group B have at least {compare_params['min_cells']} "
        "cells, and PyDESeq2 needs 2 per group. The workflow will run a "
        "cell-level Wilcoxon test instead; its p-values treat cells as "
        "independent replicates and are overconfident. Add samples to each "
        "group for a replicate-aware test."
      ),
      appearance={"message_box": "warning"}
    )

  compare_name = (wf_name.value or "").strip()
  compare_name_ok = re.fullmatch(r"[^/\s]+", compare_name) is not None
  if len(compare_name) > 0 and not compare_name_ok:
    w_text_output(
      content="Output Directory Name cannot contain spaces or '/'.",
      appearance={"message_box": "warning"}
    )

  if compare_name_ok and compare_anndata is not None:

    params = {
      "project_name": compare_name,
      "anndata_file": LatchFile(compare_anndata.path),
      "groupings": LatchFile(compare_config_path.path),
      "padj_cutoff": float(compare_params["padj_cutoff"]),
      "lfc_cutoff": float(compare_params["lfc_cutoff"]),
      "lfc_shrink": bool(compare_params["lfc_shrink"]),
      "min_cells": int(compare_params["min_cells"]),
      "min_gene_counts": int(compare_params["min_gene_counts"]),
      "covariates": compare_covariates,
    }

    compare_wf_kwargs = {}
    if COMPARE_WT_WF_VERSION is not None:
      compare_wf_kwargs["version"] = COMPARE_WT_WF_VERSION

    w = w_workflow(
      wf_name=COMPARE_WT_WF_NAME,
      params=params,
      label="Launch Workflow",
      # A workflow widget keeps its execution state by key; a new key per
      # confirmed selection gives every pairing a fresh button.
      key=f"compare_wt_workflow_{committed_selection['confirmed_at']}",
      **compare_wf_kwargs,
    )

    execution = w.value
    if execution is not None:
      # Execution IDs are unique, so consecutive launches always notify the
      # results cell even when an earlier execution is still running.
      wf_exe_signal({
        "execution_id": str(execution.id),
        "project_name": compare_name,
      })

  else:
    w_text_output(
      content="Please set Workflow inputs.",
      appearance={"message_box": "info"}
    )
    submit_widget_state()

else:
  w_text_output(
    content="Please confirm cell selections for Group A and Group B.",
    appearance={"message_box": "neutral"}
  )
  submit_widget_state()
  exit()
