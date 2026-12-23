# The name of the extension, and the version the distribution archive and
# the release notes are built for, are read from META.json.
#
# The file is in the source directory, which is not the current directory in
# a VPATH build. PGXS sets $(srcdir) when it's included (below), which is fine
# because the variables are not expanded until then.
EXTENSION    = $(shell grep -m 1 '"name":' $(srcdir)/META.json | \
               sed -e 's/[[:space:]]*"name":[[:space:]]*"\([^"]*\)",/\1/')
DISTVERSION  = $(shell grep -m 1 '[[:space:]]\{3\}"version":' $(srcdir)/META.json | \
               sed -e 's/[[:space:]]*"version":[[:space:]]*"\([^"]*\)",\{0,1\}/\1/')

MODULE_big = ddsketch
OBJS = ddsketch.o

DATA = sql/ddsketch--2.0.0-dev.sql

REGRESS      = --schedule=$(srcdir)/test/parallel_schedule
REGRESS_OPTS = --inputdir=$(srcdir)/test

PG_CONFIG = pg_config
PGXS := $(shell $(PG_CONFIG) --pgxs)
include $(PGXS)

# Keep copy.sql's files out of the build directory even when REGRESS_OPTS
# is set on the command line, replacing the default above.
#
# Prepend the launcher so a user-supplied --launcher still takes precedence
# (pg_regress uses the last one). To retain isolation with a custom launcher,
# use e.g. --launcher='sh test/isolated-psql.sh valgrind'.
override REGRESS_OPTS := --launcher='sh $(srcdir)/test/isolated-psql.sh' $(REGRESS_OPTS)

# The PGXS "uninstall" target only removes the files currently listed in DATA,
# so scripts installed by an older build (e.g. upgrade scripts that were since
# renamed or removed) would be left behind. Match the control file and versioned
# SQL scripts, not just the name prefix, which other extensions may share.
#
# A recipe can't be appended to the PGXS "uninstall" rule, so this is hooked in
# as a prerequisite (which means it runs before the PGXS part - that's fine,
# the two steps are independent).
uninstall: uninstall-stale

.PHONY: uninstall-stale
uninstall-stale:
	rm -f '$(DESTDIR)$(datadir)/extension/$(EXTENSION).control' \
		'$(DESTDIR)$(datadir)/extension/$(EXTENSION)--'*.sql

.PHONY: dist
dist:
	git -C "$(srcdir)" archive --format zip --prefix=$(EXTENSION)-$(DISTVERSION)/ \
		-o "$(CURDIR)/$(EXTENSION)-$(DISTVERSION).zip" HEAD

# Always generate the file, so that it matches the release selected by
# META.json (it's not tracked, but may be left over from an earlier build).
.PHONY: latest-changes.md
latest-changes.md: $(srcdir)/Changes $(srcdir)/META.json
	perl -e 'while (<>) {last if /^(v?\Q${DISTVERSION}\E)/; } print "Changes for v${DISTVERSION}:\n"; while (<>) { last if /^\s*$$/; s/^\s+//; print }' "$<" > $@
