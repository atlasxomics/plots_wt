new_data_signal()

w_text_output(content="""
# Compare Groups (Differential Expression)

Define two groups of cells/spots from the annotations in the AnnData object and test for differentially expressed genes with the **compare wt** Latch Workflow ([PyDESeq2](https://pydeseq2.readthedocs.io) on pseudobulk counts).
Custom annotations can be added with the lasso-select tool or filters in the **H5 Viewer** (welcome tab).

<details>
<summary><i>Compare Groups Instructions</i></summary>

1. In **Define groups by**, choose one or more **categorical** annotations, e.g. `cluster`, `condition`, `sample` or a custom label.
   > If you do not see a recently added custom annotation, refresh the data by selecting *any* annotation value.

2. For each annotation, select the values for **Group A** and **Group B**. A group is the cells that match **every** annotation; leave an annotation empty for a group to not filter on it.
   > Example: cluster `C3` in condition `treated` vs cluster `C3` in condition `control`: choose `cluster` and `condition`, select `C3` for both groups under cluster, then `treated` for Group A and `control` for Group B under condition.

3. Click **Confirm Cell Selections**. The cell counts per sample and the test that will run are shown.

4. In **Set Inputs for Compare Workflow**, enter an **Output Directory Name** (no spaces) and optionally change the statistics parameters, then click **Launch Workflow**.

5. When the Execution status is **Success**, click **Fetch Workflow Results** to load the volcano plot, MA plot, ranked genes and tables.
   - Outputs are saved to **Latch Data** in `compare_outs/<Output Directory Name>`.
   - Previous results can be reloaded with **Load in previous compare Workflow data**.
   - If the Execution is **Failed** or **Aborted**, please contact an ATX Support Scientist.

**Statistics**
- Raw counts are summed per **sample** within each group (pseudobulk); samples with fewer than *minimum cells per pseudobulk* cells in a group are dropped from that group.
- **PyDESeq2** runs when each group has **2 or more samples**. Positive log2 fold change means higher in Group A.
- With fewer than 2 samples in a group, a cell-level Wilcoxon test runs instead. These results are **exploratory**: cells from one tissue section are not independent replicates, so p-values are overconfident.
- A gene is significant when FDR < the adjusted p-value cutoff and |unshrunk log2 fold change| >= the log2FC cutoff. Shrunk fold changes (`Log2FC`) are used for ranking and the MA plot.

</details>
""")

w_text_output(content="## Define Groups for Compare Workflow")

if adata_g is None:
  w_text_output(
    content="No data loaded...",
    appearance={"message_box": "warning"}
  )
  submit_widget_state()
  exit()

if COMPARE_SAMPLE_KEY not in adata_g.obs:
  w_text_output(
    content=(
      f"No `{COMPARE_SAMPLE_KEY}` column found in the AnnData object; the "
      "compare workflow needs `obs['sample']` to build pseudobulk counts."
    ),
    appearance={"message_box": "warning"}
  )
  submit_widget_state()
  exit()

compare_obs_options = get_groupable_obs_keys(adata_g)
if len(compare_obs_options) == 0:
  w_text_output(
    content="No categorical annotations with 2 or more values found in the AnnData object.",
    appearance={"message_box": "warning"}
  )
  submit_widget_state()
  exit()

compare_filter_keys = w_multi_select(
  label="Define groups by",
  options=tuple(compare_obs_options),
  default=[choose_group_default(compare_obs_options)],
  key="compare_filter_keys",
  appearance={
    "help_text": "Annotations (.obs columns) used to define Group A and Group B; a group is the cells matching every selected annotation."
  }
)

compare_selected_keys = [
  k for k in (compare_filter_keys.value or []) if k in adata_g.obs
]

if len(compare_selected_keys) > 0:

  compare_value_widgets = {}
  for compare_key in compare_selected_keys:
    compare_key_values = sort_group_categories(
      [str(v) for v in adata_g.obs[compare_key].dropna().unique()]
    )
    compare_a_widget = w_multi_select(
      label=f"Group A: {compare_key}",
      options=tuple(compare_key_values),
      key=f"compare_group_a_{compare_key}",
      appearance={"help_text": f"Values of {compare_key} in Group A (empty = any)."}
    )
    compare_b_widget = w_multi_select(
      label=f"Group B: {compare_key}",
      options=tuple(compare_key_values),
      key=f"compare_group_b_{compare_key}",
      appearance={"help_text": f"Values of {compare_key} in Group B (empty = any)."}
    )
    w_row(items=[compare_a_widget, compare_b_widget])
    compare_value_widgets[compare_key] = (compare_a_widget, compare_b_widget)

  confirm_cells = w_button(
    label="Confirm Cell Selections",
    key="compare_confirm_cells",
  )

  if confirm_cells.value:
    # Read the drafts without subscribing so editing a value does not
    # re-trigger downstream cells; only the button publishes a selection.
    compare_filters_a = {
      k: list(a._signal.sample() or []) for k, (a, b) in compare_value_widgets.items()
    }
    compare_filters_b = {
      k: list(b._signal.sample() or []) for k, (a, b) in compare_value_widgets.items()
    }

    if not any(compare_filters_a.values()) and not any(compare_filters_b.values()):
      w_text_output(
        content="Please select at least one value for Group A or Group B.",
        appearance={"message_box": "warning"}
      )
      submit_widget_state()
    else:
      # The timestamp makes repeated confirmations of the same values
      # distinct signal updates.
      choose_group_signal({
        "filters_a": compare_filters_a,
        "filters_b": compare_filters_b,
        "confirmed_at": datetime.now().isoformat(),
      })

else:
  w_text_output(
    content="Select at least one annotation to define the groups.",
    appearance={"message_box": "neutral"}
  )
  submit_widget_state()
