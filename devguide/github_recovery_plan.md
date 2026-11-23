# Recovery of historical GitHub material

The private Forgejo tracker carries active TopoMT work while the LMMV account
is unavailable. The custodian of each source keeps the raw captures private.
The [issue map](ISSUE_TRACKING.md) records which historical TopoMT issues have
a working destination. Use the numeric source ID when captured and the
repository, record type and original URL as the fallback identity.

## Recover the issue board

Completed on 2026-11-23. The full Forgejo inventory covered open and closed
issues. The 72 imported issues matched their recorded source identities.
Forgejo #73 already covered the owner request from GitHub #199. Recovery
created 78 further issues, each with its original URL and method of recovery.
The batch used captured issue text for 53 and reconstructed 25 from versioned
developer reports. The texts of 36 captured comments were included in the
new issues with their original IDs and links. The captured author was
available for 18 of the 78 issue bodies. For the other 60, the original number
establishes absence from the migration independently of authorship.

The local report's current disposition determines the working status where
available. Otherwise the captured state determines it. This placed 31
recovered issues in the open queue and 47 in the closed history. Readback
verified all new titles, bodies and states and the title, body, state and
comment count of each of the 73 pre-existing issues. The raw inventory and
readback receipt are in the private recovery directory listed below.

## Restore comments and preserve Discussions

1. Use the existing-thread comparison to prepare the next comment delivery.
   It found 10 saved comments absent from three previously imported threads:
   one for historical #60, three for #75 and six for #76. Compare original
   comment IDs against a fresh full read of each target before appending.
   Use the MolI Git comment marker and include the original URL, author and
   date when known. The containing issue keeps its current Forgejo state.
   For the new issues, check the markers in the issue body as well as its
   comments so the 36 already restored texts are recognized on later passes.
2. Start the Discussions archive from the captured texts of all 43 threads
   named in the [resource register](discussion_resources.md) and the 10
   captured replies or comments with original URLs. Preserve the discussion
   ID, category, title and parent/reply links wherever captured. Multiple
   snapshots are historical versions of the same thread. Use the
   [action audit](discussion_actions.md) and the updated issue map to give
   readers a route from each recovered action to its Forgejo issue.
3. For partial threads, check the saved API responses, publication readbacks,
   drafts, versioned reports, receipt directories and Git history for further
   text, edits and attachments. Record whether a source is a captured posting,
   a draft or a reconstruction. Look for backups or GitHub notification mail
   in maintainer-provided exports if local sources run out. For comments on
   other components, give the owning component the recovery evidence and
   original URL so it can reconcile its own board.
4. Keep uncertain numbering gaps, missing comment bodies and inaccessible
   attachments visible. An issue body, a discussion and a pull request can
   require different treatment. Verify the record type and evidence before
   filing anything associated with an ambiguous reference.

## Reconcile with the source when access returns

After the maintainer lifts the GitHub restriction, compare a fresh complete
export against the initial migration and subsequent recovery receipts. Check
source IDs, versions, dates, authorship, states, labels, attachment availability
and parent relationships. Match previously recovered issues by ID or source
URL and preserve subsequent Forgejo work. Restore missing text only after
checking the body and comment markers for duplicates. Update current tracker
links and record any remaining differences in the map.

## Local recovery evidence

In `.cache/github_recovery_inventory_2026_11_23/`:

- `recovered_texts.json` contains original URLs, captured versions, source
  locations and hashes. `validation.json` records the comparison to the
  saved source text.
- `discussion_recovery.json` includes the MoloVol capture, whose GraphQL
  object has a number and ID but lacks a URL. The resource register
  corroborates its historical URL.
- `forgejo/prepared_batch.json` records the source and disposition of each
  recovered issue. `forgejo/publication_receipt.json` contains the verified
  mapping and body hashes. The before and after tracker snapshots are under
  the same private directory.
- `forgejo/existing_threads_comment_inventory.json` records the exact
  outstanding comments with saved text on previously imported issues.
