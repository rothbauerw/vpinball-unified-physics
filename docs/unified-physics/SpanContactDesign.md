# A ball on a band's free stretch on the shared contact path (to-do 90 step 2, section 3 item 11; lead 37, 2026-12-16 / 17)
Facts: runs/2026-12-15-lead37/result_spanmap.md, result_spancontact.md, result_spancheck.md, result_spanpaper.md, result_spangrip.md (code at 967fe05cb +
bandpost + spancheck in wt-bench-3). Builds on RingTorusDesign (rings, band posts: done in wt-bench-3).

SCOPE (user 2026-12-17, overriding lead 37's drafts): "we're not reinventing the wheel; we're changing how the existing model is handled". The band model's
physics stays exactly as it is (the path wrapping the balls, the tension, today's push Tm g_i, today's grip law, the dent damping, the plate). Step 2 changes
only how a ball's contact on a stretch is handled on the shared per-contact path. Lead 37's 2026-12-16 / 17 proposals to move the grip into the shared
friction code, to model the band's point under the ball, or to make the contact a wrapped arc are WITHDRAWN (each was redesigning the band, not handling it).

## 1. Requirement (AGREED by the user 2026-12-16)
One contact per ball per stretch (option 1; option 2, one contact per stretch for all its balls, does not fit the shared path).

## 2. What step 2 does (DRAFT for the user, rewritten to the scope 2026-12-17)
a. The per-contact check names each stretch contact and tests its terms (tension, damping, grip) apart: DONE, piece 1 (spancheck.patch 679ea469 in wt-bench-3,
   result_spancheck.md: 0 converged overs > 1e-3 on today's law; play byte-equal). Left: the plate-angle column; a run with 3+ balls on one stretch.
b. Each ball's grip memory on a stretch (today Touch xiT, xiB, kT, kB on the band, cordfixed.h:91-97, 157) moves to the ball's contact list, keyed by the
   band and its stretch, with the band posts' carry rule (bandpost: contactsystem.cpp putBackMem / takeMem; cord keyed entries) and dropped when the ball leaves
   the stretch (today as heat, CF:846-850); the band's own store, remap and snapshot part deleted. Today's grip law unchanged.
c. A ball rolling from a stretch onto a post (or back) keeps its grip: the memory passes between the two contacts by the shared join / part rule
   (ContactIdentityDesign 8 P0 (a); user 2026-12-16), not dropped and restarted as today.

## 3. Held for later (user 2026-12-16)
Rolling resistance and spin about the normal on a stretch: with to-do 58 (rubber's loss factor a measured material property, no 0.3 cap, a rolling law valid
at hit pressure; paper result_spanpaper.md showed the present law moves band hits 8-12 %).

## 4. Checks (to agree with the user)
The per-contact check on stretch contacts (with the plate column; as many balls as fit on one stretch, user 2026-12-17); no push or grip jump at a post;
Gorgar, band stress, snapshot 0; play at the setting's off value unchanged.

## 5. What it may break (to agree with the user)
Many balls on one stretch: no count limit in new code (the band's 8-ball limit is to-do 3.11). A ball leaving while gripping: memory dropped as heat (as today).
Restart and snapshot: the memory on the ball's list, cleared at play end, in the snapshot.
