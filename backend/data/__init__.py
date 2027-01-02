"""Biological data: ingestion, harmonization, quality control and provenance.

WP-11. Six subpackages, in the order data moves through them:

* `ingestion` -- HTTP clients for the external sources, and nothing else.
  A client fetches bytes and parses JSON; it does not interpret.
* `preprocessing` -- the source's payload shape turned into flat records.
* `harmonization` -- the identifiers joined across modalities.
* `quality_control` -- what is missing, what is suspect, and why.
* `provenance` -- what was fetched, from where, when, and under which
  licence, with a digest for each file.
* `registry` -- the curated collection: which molecules EVA cares about and
  which organ it assigns each to.

**The collection is curated, not crawled.** WP-11 says so directly: "Avoid
downloading every available dataset. Build a carefully curated reference
collection first." The collection here is twenty-nine molecules, each one a
molecular correlate of something EVA already models mechanistically -- the
hormone a partition secretes, the transporter a flux goes through, the
enzyme a rate rule is named after. That makes the data answerable to the
simulation rather than merely adjacent to it.
"""
