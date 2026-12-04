w_text_output(content="""
## Select Data
<details>
<summary><i>Instructions</i></summary>

**Loading data**
- Click the **Select File** icon and choose a `.h5ad` file from Latch Data.
- The file should contain a valid AnnData object.
- For faster loading, select a reduced object such as `combined_sm.h5ad` when
  one is available.
- The notebook will use `sample`, `condition`, and `cluster` from `.obs` when present, but these columns are optional.
- Loading large datasets into memory may take several minutes.
- If the notebook becomes frozen, try refreshing the browser tab or clicking the Run All In Tab button in the Run All dropdown menu.

</details>
""")

# Select input data -----------------------------------------------------------

data_path = w_ldata_picker(
  label="AnnData H5AD file",
  key="data_path",
  appearance={
    "placeholder": "Select a .h5ad file"
  }
)

# Load .h5ad file -------------------------------------------------------------

if data_path.value is not None:

  if data_path.value.is_dir():
      w_text_output(
          content="Selected resource must be a `.h5ad` file, not a directory.",
          appearance={"message_box": "danger"}
      )
      submit_widget_state()
      exit()

  adata_path = data_path.value

  adata_filename = adata_path.name()
  if not adata_filename.endswith(".h5ad"):
      w_text_output(
          content="Selected file must end with `.h5ad`.",
          appearance={"message_box": "danger"}
      )
      submit_widget_state()
      exit()

  local_adata_path = Path(adata_path.name())

  if not adata_filename.endswith("_sm.h5ad"):
    w_text_output(
      content=(
        f"You selected `{adata_filename}`. If a sibling reduced object exists "
        f"(for example `{adata_filename[:-5]}_sm.h5ad`), selecting it will "
        "usually load faster."
      ),
      appearance={"message_box": "info"}
    )
    submit_widget_state()

  # Download file -------------------------------------------------------------

  w_text_output(
    content="Downloading and reading the AnnData file; this may take a few minutes...",
    appearance={"message_box": "info"}
  )
  submit_widget_state()

  try:
    adata_path.download(local_adata_path, cache=True)
  except Exception as e:
    w_text_output(
      content=f"Error downloading input file: {e}",
      appearance={"message_box": "danger"}
    )
    submit_widget_state()
    exit()

  # Load file -----------------------------------------------------------------

  try:
    adata = sc.read_h5ad(local_adata_path)
  except Exception as e:
    w_text_output(
      content=f"Error loading AnnData object: {e}\nPlease check input file.",
      appearance={"message_box": "danger"}
    )
    submit_widget_state()
    exit()

  if not isinstance(adata, AnnData):
    w_text_output(
      content="Selected file did not load as an AnnData object.",
      appearance={"message_box": "danger"}
    )
    submit_widget_state()
    exit()

  # Compatibility alias for tabs that still refer to the primary object as adata_g.
  adata_g = adata

  # Normalize common alternate metadata names without requiring them.
  adata = rename_obs_keys(adata)
  adata_g = adata

  orientation_warnings = check_anndata_orientation(adata)
  for warning in orientation_warnings:
    w_text_output(
      content=warning,
      appearance={"message_box": "warning"}
    )
    submit_widget_state()

  for col in ["n_fragment", "n_counts", "total_counts"]:
    if col in adata.obs_keys():
      adata.obs[col] = pd.to_numeric(adata.obs[col], errors="ignore")

  for group in get_groups(adata):
      if isinstance(adata.obs[group].dtype, pd.CategoricalDtype):
          # Neighborhood matrices follow the stored categorical order. Keep
          # that order while normalizing labels to strings for plot controls.
          adata.obs[group] = adata.obs[group].cat.rename_categories(str)
      elif adata.obs[group].dtype != object:
          adata.obs[group] = adata.obs[group].astype(str)

  available_features = list(adata.var_names)
  filtered_groups = {}

  missing_recommended = [
    col for col in ["sample", "condition", "cluster"]
    if col not in adata.obs
  ]
  if missing_recommended:
    w_text_output(
      content=(
        "Loaded without optional obs column(s): "
        + ", ".join(missing_recommended)
        + ". Some default groupings will use other available metadata columns."
      ),
      appearance={"message_box": "warning"}
    )
    submit_widget_state()

  excluded_group_cols = get_excluded_groupable_obs_keys(adata)
  if excluded_group_cols:
    preview_cols = excluded_group_cols[:10]
    remaining_count = len(excluded_group_cols) - len(preview_cols)
    message = (
      "Excluded high-cardinality or ID-like obs column(s) from grouping "
      "controls: "
      + ", ".join(preview_cols)
    )
    if remaining_count > 0:
      message += f", and {remaining_count} more"
    message += "."
    w_text_output(
      content=message,
      appearance={"message_box": "info"}
    )
    submit_widget_state()

  spatial_layout_key = get_spatial_layout_key(adata)
  if "sample" in adata.obs and spatial_layout_key is not None and "spatial_offset" not in adata.obsm_keys():
      n_samples = adata.obs["sample"].nunique()
      if n_samples > 0:
        n_cols = min(2, max(1, n_samples))
        n_rows = math.ceil(n_samples / n_cols)
        try:
          process_matrix_layout(
            adata,
            n_rows=n_rows,
            n_cols=n_cols,
            tile_spacing=300,
            spatial_key=spatial_layout_key,
            new_obsm_key="spatial_offset",
            sample_order_mode="sample"
          )
        except Exception as e:
          w_text_output(
            content=f"Could not create combined sample spatial layout: {e}",
            appearance={"message_box": "warning"}
          )
          submit_widget_state()

  reorder_obs_columns(adata)
  drop_obs_column([adata], col_to_drop="orig.ident")

  w_text_output(
    content=f"Data successfully loaded: {adata.n_obs} observations x {adata.n_vars} features.",
    appearance={"message_box": "success"}
  )
  submit_widget_state()

  choose_subset_signal(False)
  refresh_h5_signal(False)

  # Compare tab state: a new object invalidates groups, launches and results.
  compare_config_path = None
  compare_results = None
  choose_group_signal(False)
  barcodes_signal(False)
  wf_exe_signal(False)
  wf_results_signal(False)

  new_data_signal(True)
else:
  # Reset dynamic globals when no data path is selected.
  adata = None
  adata_g = None
  adata_path = None
  available_features = []
  filtered_groups = {}
  choose_subset_signal(False)
  refresh_h5_signal(False)

  compare_config_path = None
  compare_results = None
  choose_group_signal(False)
  barcodes_signal(False)
  wf_exe_signal(False)
  wf_results_signal(False)

  new_data_signal(True)
