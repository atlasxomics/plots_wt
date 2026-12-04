new_data_signal()

if adata_g is None:
  w_text_output(content="   ")
  exit()

choose_group_signal()

committed_selection = choose_group_signal.sample()
selection_ready = (
  isinstance(committed_selection, dict)
  and all(k in adata_g.obs for k in committed_selection.get("filters_a", {}))
)

if selection_ready:
  compare_filters_a = committed_selection["filters_a"]
  compare_filters_b = committed_selection["filters_b"]
  compare_label_a = compare_group_label(compare_filters_a)
  compare_label_b = compare_group_label(compare_filters_b)

  compare_mask_a = compare_filter_mask(adata_g, compare_filters_a)
  compare_mask_b = compare_filter_mask(adata_g, compare_filters_b)
  groupA_cells = list(adata_g.obs_names[compare_mask_a])
  groupB_cells = list(adata_g.obs_names[compare_mask_b])

  if len(groupA_cells) == 0 or len(groupB_cells) == 0:
    w_text_output(
      content=(
        f"Both groups must contain at least one cell (Group A: "
        f"{len(groupA_cells)}, Group B: {len(groupB_cells)})."
      ),
      appearance={"message_box": "danger"}
    )
    submit_widget_state()
    barcodes_signal(False)
    exit()

  compare_n_shared = int((compare_mask_a & compare_mask_b).sum())
  if compare_n_shared > 0:
    w_text_output(
      content=(
        f"The groups share {compare_n_shared} cells; please choose "
        "non-overlapping groups (for example, give the groups different "
        "values of at least one annotation)."
      ),
      appearance={"message_box": "danger"}
    )
    submit_widget_state()
    barcodes_signal(False)
    exit()

  w_text_output(
    content=(
      f"**Group A** ({compare_label_a}): {len(groupA_cells)} cells  \n"
      f"**Group B** ({compare_label_b}): {len(groupB_cells)} cells"
    ),
    appearance={"message_box": "success"}
  )

  compare_cells_per_sample, _, _, _ = compare_pseudobulk_preview(
    adata_g, compare_mask_a, compare_mask_b, COMPARE_DEFAULTS["min_cells"]
  )
  w_table(
    label="Cells per sample in each group",
    source=compare_cells_per_sample,
    key="compare_cells_per_sample",
  )

  try:
    wf_name._signal(None)
  except NameError:
    pass

  compare_config_path = None
  try:
    compare_payload = {
      "groupA": groupA_cells,
      "groupB": groupB_cells,
      "groupA_label": compare_label_a,
      "groupB_label": compare_label_b,
      "annotation": sorted(set(compare_filters_a) | set(compare_filters_b)),
    }
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as f:
      json.dump(compare_payload, f)
      compare_local_cfg = f.name
    compare_dataset_slug = re.sub(
      r"[^A-Za-z0-9._-]+", "_", Path(adata_path.name()).stem
    ).strip("._-") or "dataset"
    compare_timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    compare_config_path = LPath(
      f"{adata_path.path.rsplit('/', 1)[0]}/compare_config_{compare_dataset_slug}"
      f"_A{len(groupA_cells)}_B{len(groupB_cells)}_{compare_timestamp}.json"
    )
    compare_config_path.upload_from(Path(compare_local_cfg))
  except Exception as e:
    w_text_output(
      content=f"Failed to upload the group selections to Latch Data: {e}",
      appearance={"message_box": "danger"}
    )
    submit_widget_state()
    barcodes_signal(False)
    exit()

  barcodes_signal({
    **committed_selection,
    "groupA_label": compare_label_a,
    "groupB_label": compare_label_b,
  })
  w_text_output(
    content=(
      "Selections are ready for the Workflow! "
      f"Config saved to `{compare_config_path.path}`."
    ),
    appearance={"message_box": "success"}
  )
  submit_widget_state()

else:
  barcodes_signal(False)
  w_text_output(content="   ")
  submit_widget_state()
  exit()
