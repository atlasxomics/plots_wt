new_data_signal()

w_text_output(content="""## Compare Workflow Results""")

if adata_g is None:
  w_text_output(content="   ")
  exit()


def compare_show_loaded(res_path):
  """Load a compare_wt output folder; return its results or None.

  The caller assigns the return value to compare_results at cell level.
  Plots keeps cell globals as signals, and `global x; x = ...` inside a
  function bypasses that, so later reads of x fail with
  "'dict' object has no attribute 'sample'".
  """
  try:
    loaded = compare_load_results(res_path)
  except (FileNotFoundError, ValueError, LatchPathError) as e:
    w_text_output(content=str(e), appearance={"message_box": "warning"})
    submit_widget_state()
    wf_results_signal(False)
    return None
  w_text_output(
    content=f"Loaded results from `{loaded['path']}`.",
    appearance={"message_box": "success"}
  )
  submit_widget_state()
  return loaded


load_compare_box = w_checkbox(
  label="Load in previous compare Workflow data",
  key="compare_load_previous",
  default=False,
  appearance={"description": "Select a compare_outs folder from Latch Data to plot."}
)

if not load_compare_box.value:

  wf_exe_signal()
  launched_workflow = wf_exe_signal.sample()
  if isinstance(launched_workflow, dict):
    launched_execution_id = launched_workflow.get("execution_id")
    launched_project_name = launched_workflow.get("project_name")

    get_results = w_button(
      label="Fetch Workflow Results",
      key=f"fetch_compare_results_{launched_execution_id}",
    )
    w_text_output(content="Click to load in Execution results.")

    if get_results.value:
      try:
        compare_account = Account.current()
        compare_account.load()
        list_resp = post(
          url=config.api.execution.list,
          headers={"Authorization": get_auth_header()},
          json={"ws_account_id": f"{compare_account.id}"},
        ).json()
        status = list_resp[str(launched_execution_id)].get("status")
      except Exception as e:
        status = None
        w_text_output(
          content=f"Could not get the Execution status: {e}",
          appearance={"message_box": "warning"}
        )
        submit_widget_state()

      if status == "SUCCEEDED":
        compare_results = compare_show_loaded(LPath(f"{COMPARE_OUTS_ROOT}/{launched_project_name}"))
        if compare_results is not None:
          # A fresh value each load so the results cell redraws.
          wf_results_signal(datetime.now().isoformat())

      elif status in ["ABORTED", "FAILED"]:
        w_text_output(
          content="Workflow Execution failed or aborted, please check Execution logs.",
          appearance={"message_box": "warning"}
        )
        submit_widget_state()
        wf_results_signal(False)

      elif status in ["UNDEFINED", "RUNNING", "QUEUED", "INITIALIZING"]:
        w_text_output(
          content="Workflow still running, click the button again once it has completed.",
          appearance={"message_box": "warning"}
        )
        submit_widget_state()
        wf_results_signal(False)

      elif status is not None:
        w_text_output(
          content=f"Unknown Execution status: {status}",
          appearance={"message_box": "neutral"}
        )
        submit_widget_state()

  else:
    w_text_output(
      content="Awaiting Workflow launch...",
      appearance={"message_box": "neutral"}
    )
    submit_widget_state()

else:
  compare_path = w_ldata_picker(
    label="compare_outs folder",
    key="compare_path",
    appearance={
      "placeholder": "Select an output directory from Latch Data `/compare_outs/`."
    }
  )
  load_compare_button = w_button(label="Load Data", key="compare_load_button")

  if load_compare_button.value:
    if compare_path.value is None:
      w_text_output(
        content="Please select a compare_outs folder.",
        appearance={"message_box": "warning"}
      )
      submit_widget_state()
    elif not compare_path.value.is_dir():
      w_text_output(
        content="Selected resource is not a directory; please select a directory.",
        appearance={"message_box": "warning"}
      )
      submit_widget_state()
    else:
      compare_results = compare_show_loaded(compare_path.value)
      if compare_results is not None:
        # A fresh value each load so the results cell redraws.
        wf_results_signal(datetime.now().isoformat())
