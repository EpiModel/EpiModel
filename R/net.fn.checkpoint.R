# Check if the `.checkpoint` controls are present and well formed
netsim_is_checkpointed <- function(control) {
  ckpt_file_check <-
    is.character(control[[".checkpoint.dir"]]) &&
    length(control[[".checkpoint.dir"]]) == 1

  ckpt_steps_check <-
    is.numeric(control[[".checkpoint.steps"]]) &&
    length(control[[".checkpoint.steps"]]) == 1 &&
    control[[".checkpoint.steps"]] > 0

  return(ckpt_file_check && ckpt_steps_check)
}

# Check the existence of a checkpoint file
netsim_is_resume_checkpoint <- function(control, s) {
  resume_checkpoint <- FALSE
  if (control[[".checkpointed"]])
    resume_checkpoint <- file.exists(netsim_get_checkpoint_filename(control, s))

  return(resume_checkpoint)
}

netsim_load_checkpoint <- function(control, s) {
  checkpoint_path <- netsim_get_checkpoint_filename(control, s)
  dat <- readRDS(checkpoint_path)
  message(
    "Simulation ", s, " - Restarting from step ", get_current_timestep(dat),
    " - file: \"", checkpoint_path, "\""
  )
  return(dat)
}

netsim_save_checkpoint <- function(dat, s) {
  if (!dir.exists(get_control(dat, ".checkpoint.dir")))
    dir.create(get_control(dat, ".checkpoint.dir"), recursive = TRUE)

  checkpoint_file_name <- netsim_get_checkpoint_filename(dat[["control"]], s)
  tmp_file_name <- paste0(checkpoint_file_name, "_tmp")

  # Compiled network models are rebuilt from the saved simulation state.
  dat$ergmkit_models <- NULL
  saveRDS(dat, tmp_file_name,
          compress = get_control(dat, ".checkpoint.compress"))

  if (file.exists(checkpoint_file_name)) file.remove(checkpoint_file_name)
  file.rename(tmp_file_name, checkpoint_file_name)

  message(
    "Simulation ", s, " - Checkpoint at step ", get_current_timestep(dat),
    " - file: \"", checkpoint_file_name, "\""
  )

  invisible(dat)
}


netsim_get_checkpoint_filename <- function(control, s) {
  paste0(control[[".checkpoint.dir"]], "/", s, ".rds")
}

# Remove the checkpoint files of each simulation, then the checkpoint directory
# if nothing else is left in it
#
netsim_clear_checkpoint <- function(control) {
  if (control[[".checkpointed"]]) {
    ckpt_files <- vapply(seq_len(control$nsims), netsim_get_checkpoint_filename,
                         character(1), control = control)
    unlink(c(ckpt_files, paste0(ckpt_files, "_tmp")))

    ckpt_dir <- control[[".checkpoint.dir"]]
    if (dir.exists(ckpt_dir) &&
          length(list.files(ckpt_dir, all.files = TRUE, no.. = TRUE)) == 0) {
      unlink(ckpt_dir, recursive = TRUE)
    }
  }
  invisible(TRUE)
}
