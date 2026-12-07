#!/bin/sh
# Entrypoint of the TB-PRISM Docker image: runs the container's command as
# the user who owns the data, not as root, and with group write permission,
# so that everything the pipeline creates in master_dir and the project
# directories belongs to that user and their group.
#
# Without this, a container runs as root unless `docker run --user` is
# given, and every directory and file it creates on a mounted host path is
# owned by root. Later runs (with or without Docker) then can't write there.
#
# Who to run as, in order:
#   1. TB_PRISM_UID / TB_PRISM_GID, if set (`docker run -e TB_PRISM_UID=...`).
#   2. `docker run --user`, if given: the container then doesn't start as
#      root, and that user is kept as is.
#   3. The owner and group of $TB_PRISM_MASTER_DIR (the mounted master_dir).
#      Using its group means files get the same group as master_dir, so a
#      master_dir shared through a group (e.g. `chgrp -R lab master_dir`)
#      stays shared.
#
# It never falls back to root. If none of these gives a user other than
# root (no master_dir given or mounted, or a master_dir owned by root), it
# stops with an error saying what to pass. The only way to run as root is
# to ask for it: -e TB_PRISM_UID=0.
#
# In every case the umask is 0002: new directories are rwxrwxr-x and new
# files rw-rw-r--, so members of the group can write to them too. Set
# TB_PRISM_UMASK to use another one (e.g. 0022 for no group write).
set -eu

umask "${TB_PRISM_UMASK:-0002}"

# Only root can switch user. Started with --user: keep that user.
if [ "$(id -u)" != "0" ]; then
  # That user usually has no home directory in the image; give the R
  # first-run prompts (which save to ~/.Renviron) a writable one.
  if [ -z "${HOME:-}" ] || [ "$HOME" = "/" ] || [ ! -w "$HOME" ]; then
    export HOME=/tmp
  fi
  exec "$@"
fi

uid="${TB_PRISM_UID:-}"
gid="${TB_PRISM_GID:-}"

refuse_root() {
  {
    echo "tbprism: $1"
    echo "tbprism: The container does not run as root, so that files it creates"
    echo "  belong to you, not to root. Run it as yourself, in one of these ways:"
    echo "  - mount your master_dir and name it:"
    echo "      -v /path/to/master_dir:/path/to/master_dir -e TB_PRISM_MASTER_DIR=/path/to/master_dir"
    echo "  - or give your user and group:  --user \"\$(id -u):\$(id -g)\""
    echo "  To run as root anyway, pass -e TB_PRISM_UID=0."
  } >&2
  exit 1
}

if [ -z "$uid" ]; then
  if [ -z "${TB_PRISM_MASTER_DIR:-}" ]; then
    refuse_root "No master_dir given (TB_PRISM_MASTER_DIR is not set) and no user to run as."
  fi
  if [ ! -d "$TB_PRISM_MASTER_DIR" ]; then
    refuse_root "TB_PRISM_MASTER_DIR ($TB_PRISM_MASTER_DIR) is not a directory inside the container - is it mounted with -v?"
  fi
  uid=$(stat -c %u "$TB_PRISM_MASTER_DIR")
  [ -n "$gid" ] || gid=$(stat -c %g "$TB_PRISM_MASTER_DIR")
  if [ "$uid" = "0" ]; then
    echo "tbprism: master_dir ($TB_PRISM_MASTER_DIR) belongs to root. Give it to yourself:" >&2
    echo "  sudo chown -R \"\$(id -u):\$(id -g)\" $TB_PRISM_MASTER_DIR" >&2
    refuse_root "master_dir belongs to root, so its owner can't be used as the user to run as."
  fi
fi

# Asked for explicitly with -e TB_PRISM_UID=0.
if [ "$uid" = "0" ]; then
  echo "tbprism: running as root (TB_PRISM_UID=0): new files will belong to root." >&2
  exec "$@"
fi

[ -n "$gid" ] || gid="$uid"

# Give the user a name and a home directory inside the container. The
# name is what the pipeline puts in its log file's name
# (TB-PRISM_<user>.log): pass -e TB_PRISM_USER="$(whoami)" so it matches
# the log of runs outside Docker; without a name it would be "unknown".
# The home directory is where the R first-run prompts save ~/.Renviron.
# These entries only exist in this container.
name="${TB_PRISM_USER:-tbprism}"
if ! getent passwd "$uid" >/dev/null; then
  getent passwd "$name" >/dev/null && name="tbprism$uid"
  echo "$name:x:$uid:$gid:TB-PRISM user:/tmp:/bin/sh" >> /etc/passwd
fi
if ! getent group "$gid" >/dev/null; then
  gname="tbprism"
  getent group "$gname" >/dev/null && gname="tbprism$gid"
  echo "$gname:x:$gid:" >> /etc/group
fi
if [ -z "${HOME:-}" ] || [ "$HOME" = "/root" ]; then
  export HOME=/tmp
fi
export USER="$(getent passwd "$uid" | cut -d: -f1)"

exec setpriv --reuid="$uid" --regid="$gid" --clear-groups -- "$@"
