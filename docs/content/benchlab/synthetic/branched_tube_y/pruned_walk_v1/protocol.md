# Pruning the graph before allowing level steps

Use the frozen 85-region Y with a 2.4 Å probe. Take α (east) as the entry,
β (west) and γ (north) as distinct absorbing exits. Preserve the original
minimum interior-hop distances from α. The previous eastern-entry batch
supplies the choice of seed, 20261209.

In each round remove every region that has no surviving neighbor at equal
or greater depth. Apply each round simultaneously until the graph stops
changing. In the crossing model an available β or γ hull patch supplies
an absorbing successor and keeps its incident region in the graph. Also
check the literal interior-neighbor rule, which can remove a region that
offers a direct exit. Record the rounds, retained regions and surviving
source and destination patches. If the two graphs differ, run both.

Inject 10,000 walkers uniformly over the surviving α patches. Order starts
by region ID and offer the same equally weighted patch choices as in the
previous batch, now also allowing neighbors at equal depth. Order interior
crossings by neighbor ID and absorbing crossings by mouth ID. Sample one
crossing at each step with Python's seeded `random.Random.randrange`.
Return through α is disallowed. Classify a walker as trapped when it
enters a closed connected equal-depth group with no exit and no transition
to a greater depth. Any walker entering such a group stays there forever.
A step limit would misclassify long walks on levels that do have an exit.

As a control, traverse the allowed edges backwards from β and γ to find
all regions with a nondecreasing path to either exit. If local pruning
retains regions outside this set, repeat the same seeded batch on its
induced graph. Renormalize the crossing probabilities on the surviving
neighbors in each run and report the results separately. The comparison
tests which pruning rule, if either, guarantees eventual exit on this
finite graph. All changes apply to copies of the captured connectivity.
