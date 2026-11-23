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

## Second local recovery — 2026-11-23

The second pass inspected the saved tool results from 56 TopoMT workspace
sessions before the migration. All substantiated issue identities already
had a Forgejo destination. The pass recovered original issue text for 15
of the 25 entries reconstructed from devguide and later versions for
historical #76 and #159. Each original was appended to its mapped issue
with its URL, capture provenance and known metadata. The working issue
titles, bodies and states were checked against Forgejo after posting.
The recovery now holds original text for 68 of the 78 new issues.
Captured metadata identifies LMMV as author of 47 of the 78.

The comparison checked 88 original comment IDs against the issue bodies
and comments in Forgejo. Twenty missing comment texts were appended and
verified, keeping each original identity.

| Historical GitHub issue | Forgejo issue | Recovered comments |
| --- | --- | ---: |
| #60 | [#37](https://git.uibcdf.org/MolI/topomt/issues/37) | 1 |
| #75 | [#62](https://git.uibcdf.org/MolI/topomt/issues/62) | 6 |
| #76 | [#41](https://git.uibcdf.org/MolI/topomt/issues/41) | 9 |
| #77 | [#63](https://git.uibcdf.org/MolI/topomt/issues/63) | 1 |
| #159 | [#115](https://git.uibcdf.org/MolI/topomt/issues/115) | 1 |
| #181 | [#136](https://git.uibcdf.org/MolI/topomt/issues/136) | 2 |

The 47 Forgejo closures still reflect the working dispositions documented at
recovery. A captured GitHub closure is available for 30. The saved API state
for 13 only shows them open at the time of capture, and four have only the
local resolution record (#173, #183, #192 and #193). Reconcile the final
historical states with a fresh export when access returns.

The private Discussions archive now has an index and a readable page for
each of the 43 threads named in the [resource register](discussion_resources.md).
It preserves the captured topic versions and the 10 captured replies or
comments with original URLs. The parent and reply identities remain available
in the raw snapshots. The [action audit](discussion_actions.md) and issue map
connect those threads to their working Forgejo issues. Local captures related
to BindingMT #111 and #112 are available for reconciliation by that component.

## Remaining recovery routes

1. For partial threads, check the saved API responses, publication readbacks,
   drafts, versioned reports, receipt directories and Git history for further
   text, edits and attachments. Record whether a source is a captured posting,
   a draft or a reconstruction. Look for backups or GitHub notification mail
   in maintainer-provided exports if local sources run out. For comments on
   other components, give the owning component the recovery evidence and
   original URL so it can reconcile its own board.
2. Keep uncertain numbering gaps, missing comment bodies and inaccessible
   attachments visible. An issue body, a discussion and a pull request can
   require different treatment. Verify the record type and evidence before
   filing anything associated with an ambiguous reference.

## Reconcile with the source when access returns

After the maintainer lifts the GitHub restriction, compare a fresh complete
export against the initial migration and subsequent recovery receipts. Check
source IDs, versions, dates, authorship, states, labels, attachment availability
and parent relationships. Match previously recovered issues by ID or source
URL and preserve subsequent Forgejo work. Restore missing text only after
checking the body and comment markers for duplicates. Check the 36 comments
copied into new issue bodies and the 20 appended as separate comments.
Update current tracker links and record any remaining differences in the map.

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
- `forgejo/existing_threads_comment_inventory.json` records the first
  comparison of comments on previously imported issues.
- `second_pass/session_readback.json` holds the additional captured records,
  with the source session and line. `second_pass/receipt.json` and
  `second_pass/receipt_later_versions.json` map recovered texts to their
  verified Forgejo comments.
- `second_pass/discussions/README.md` is the local archive index.
  `second_pass/bindingmt_111_112_local_captures.json` holds the cross-component
  evidence for 17 distinct original URLs.
