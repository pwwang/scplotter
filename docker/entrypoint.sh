#!/bin/sh
set -e

# Default command (when none is given): interactive R with scplotter preloaded
# through /usr/lib/R/etc/Rprofile.site.
if [ "$#" -eq 0 ]; then
  set -- R --quiet
fi

exec "$@"
