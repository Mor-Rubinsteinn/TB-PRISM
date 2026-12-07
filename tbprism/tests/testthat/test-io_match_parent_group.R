setgid_bit = strtoi("2000", 8L)
has_setgid = function(p) bitwAnd(as.integer(file.info(p)$mode), setgid_bit) != 0
gid_of = function(p) file.info(p, extra_cols = TRUE)$gid

# A fresh directory with the setgid bit, like a group-shared master_dir.
make_shared_dir = function() {
  d = tempfile("shared")
  dir.create(d)
  Sys.chmod(d, "2775", use_umask = FALSE)
  skip_if_not(has_setgid(d), "can't set the setgid bit here")
  d
}

# A directory that lost its setgid bit, like MultiQC's multiqc_data/.
make_unshared_subdir = function(d) {
  sub = file.path(d, "multiqc_data")
  dir.create(sub)
  Sys.chmod(sub, "0775", use_umask = FALSE)
  if (has_setgid(sub)) skip("can't clear the setgid bit here")
  sub
}

test_that("restores the setgid bit on subdirectories of a shared directory", {
  d = make_shared_dir()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  sub = make_unshared_subdir(d)
  deeper = file.path(sub, "deeper")
  dir.create(deeper)
  Sys.chmod(deeper, "0775", use_umask = FALSE)
  f = file.path(sub, "multiqc.log")
  writeLines("x", f)
  Sys.chmod(f, "0664", use_umask = FALSE)

  changed = io_match_parent_group(d)

  expect_true(has_setgid(sub))
  expect_true(has_setgid(deeper))
  expect_setequal(normalizePath(changed), normalizePath(c(sub, deeper)))
  # Only the setgid bit was added to directories; files' modes are unchanged.
  expect_equal(as.character(file.info(sub)$mode), "2775")
  expect_equal(as.character(file.info(f)$mode), "664")
})

test_that("gives files the shared directory's group", {
  groups = as.integer(strsplit(system2("id", "-G", stdout = TRUE), " ")[[1]])
  d = make_shared_dir()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  other = setdiff(groups, gid_of(d))
  skip_if(length(other) == 0, "the user belongs to only one group")
  sub = make_unshared_subdir(d)
  f = file.path(sub, "multiqc.log")
  writeLines("x", f)
  fs::file_chown(f, group_id = other[1])
  skip_if(gid_of(f) == gid_of(d), "can't change the group here")

  io_match_parent_group(d)

  expect_equal(gid_of(f), gid_of(d))
  expect_equal(gid_of(sub), gid_of(d))
})

test_that("does nothing in a directory without the setgid bit", {
  d = tempfile("plain")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  Sys.chmod(d, "0775", use_umask = FALSE)
  skip_if(has_setgid(d), "can't clear the setgid bit here")
  sub = file.path(d, "sub")
  dir.create(sub)
  Sys.chmod(sub, "0775", use_umask = FALSE)

  expect_length(io_match_parent_group(d), 0)
  expect_false(has_setgid(sub))
})

test_that("leaves symlinks and their targets alone", {
  d = make_shared_dir()
  outside = tempfile("outside")
  dir.create(outside)
  Sys.chmod(outside, "0775", use_umask = FALSE)
  on.exit(unlink(c(d, outside), recursive = TRUE), add = TRUE)
  file.symlink(outside, file.path(d, "link"))

  expect_length(io_match_parent_group(d), 0)
  expect_false(has_setgid(outside))
})

test_that("a group-shared master_dir gives the group write permission, whatever the umask", {
  d = make_shared_dir()
  old = Sys.umask("022")
  on.exit({ Sys.umask(old); unlink(d, recursive = TRUE) }, add = TRUE)

  prev = io_group_shared_umask(d)
  expect_equal(as.character(prev), "22")
  expect_equal(as.character(Sys.umask(NA)), "2")
  dir.create(file.path(d, "sub"))
  writeLines("x", file.path(d, "sub", "f"))
  expect_equal(as.character(file.info(file.path(d, "sub"))$mode), "2775")
  expect_equal(as.character(file.info(file.path(d, "sub", "f"))$mode), "664")

  # Already group-writable: nothing to change.
  expect_null(io_group_shared_umask(d))
})

test_that("a master_dir that isn't group-shared keeps the umask", {
  d = tempfile("plain")
  dir.create(d)
  Sys.chmod(d, "0755", use_umask = FALSE)
  old = Sys.umask("022")
  on.exit({ Sys.umask(old); unlink(d, recursive = TRUE) }, add = TRUE)
  skip_if(has_setgid(d), "can't clear the setgid bit here")

  expect_null(io_group_shared_umask(d))
  expect_equal(as.character(Sys.umask(NA)), "22")
  expect_null(io_group_shared_umask(file.path(d, "missing")))
  expect_null(io_group_shared_umask(NULL))
})

test_that("does nothing for a path that isn't a directory", {
  f = tempfile()
  writeLines("x", f)
  on.exit(unlink(f), add = TRUE)
  expect_length(io_match_parent_group(f), 0)
  expect_length(io_match_parent_group(tempfile("missing")), 0)
})
