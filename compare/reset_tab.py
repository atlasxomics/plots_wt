new_data_signal()

if adata_g is None:
  w_text_output(content="   ")
  exit()

compare_reset = w_button(label="Reset Tab", key="compare_reset_tab")

if compare_reset.value:
  choose_group_signal(False)
  barcodes_signal(False)
  wf_exe_signal(False)
  wf_results_signal(False)
  compare_config_path = None
  compare_results = None

  if "compare_filter_keys" in globals():
    compare_filter_keys._signal(None)
  if "compare_value_widgets" in globals():
    for compare_a_w, compare_b_w in compare_value_widgets.values():
      compare_a_w._signal(None)
      compare_b_w._signal(None)
  if "wf_name" in globals():
    wf_name._signal("")
  if "load_compare_box" in globals():
    load_compare_box._signal(False)
  if "compare_path" in globals():
    compare_path._signal(None)

  compare_reset._signal(False)
  new_data_signal(True)
