# Following what the ball touches (lead 41, 2026-12-20; DRAFT, reviewed with the user section by section; nothing built)
Requirements: Requirements.txt O1-O7 and J1-J9 (agreed). Tags: [code] read in the code; [meas] measured, with its run; [inf] reasoned only; [prop] proposed.
Rule for this design: it reuses what exists (load-time pieces and their neighbour lists, per-piece kept gaps, touch prediction and the touch check, the contact
list and its matching, the one law); anything new is named as new. A throwaway prototype is timed on the worst frames, timers off, before any real build.

## 1. A pressed place (the thing followed)
1.1 Physics [inf]: the ball's dent on a hard surface is a patch about 0.3-0.5 mm across (sqrt(R d) at 5-20 um); an object's pieces (faces, edges, corners,
    curves) are millimetres to centimetres. So a dent nearly always lies on one piece, sits across one join for a moment, and moves on.
1.2 A pressed place is one connected dent on one object: the ball's overlap with that object at one place. Its state (grip stretch, roll and twist angles) belongs
    to the place, not to a piece, and moves with it across pieces (O1). Two places on one object exist only where the ball presses at two separate places (O2).
1.3 The pieces are only a description of where the object's surface is. They decide the place's depth, push direction and shape at each ball position; they
    never decide what the place is.
1.4 Today [code]: the read rediscovers the pressed pieces every round over every piece within the cycle's reach (CORE FeatureReadHeld), merges them (soft cut,
    sink, MergeBars), and the friction step maps them back to the ball's contact list by piece ids and links every round (GS CidGroups); the list itself is
    formed and matched only at the accepted step's end (GS ContactListAccept).

## 2. Following a place through a step's rounds [prop; to write after section 1 is agreed]
## 3. A new place: predicted at the step start, checked at its end (J1-J9) [prop; to write]
## 4. A place's memory across pieces, joining and parting (O1, O6) [prop; to write]
## 5. Cost against the project goal (O5): the prototype and what it must measure [prop; to write]
## 6. What it removes, what it keeps; what breaks (DevelopmentRules 7) [prop; to write]
