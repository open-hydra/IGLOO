# INFO — id_rows (a 64-bit parcel ID through a particle-file row)

A parcel ID is a 64-bit integer. A particle-file row is a list of reals: an ID column carries the ID's bits
(`transfer`), and `IGLOO_fmt`'s `Jw` prints them as `Iw` prints the integer. The ID columns are 20 characters wide
(the plane file's ID and parent 2 × 20, `rec_id_layout(.true.)`) in a time-accurate run and, in a steady sweep, for a
material that sheds breakup children or can write an ID above 9 999 999 (`rec_wide_ids`); else 8 (the plane file's
10), which hold 7 digits with a blank before them.

## Tests (`test_id_rows.f90`, ctest `test_id_rows`, labels `unit;infrastructure;output`)

The oracle is the compiler runtime's `Iw` of the same integer:

- `J20` of 2^60 + 1 and of −(2^63 − 1), exact;
- `J8` of 25025: the bytes of `I8` of 25025.0;
- `J8` of 123456789: asterisks, as `I8` prints it;
- `J20` of IDs whose bits are a subnormal (every ID below 2^52) or an Inf or NaN pattern (from
  0x7FF0000000000000 on), a signalling NaN included: a J slot is only copied and printed, so its bits survive;
- the witness that a real cannot carry such an ID: `I20` of real(2^60 + 1) prints asterisks;
- one exit row and one plane row of the wide layouts through `rec_push`, `rec_emit` and the text stream: ID
  100 100 100 101 and its parent 100 100 101 in full, no asterisk;
- the width rule: `ID_NARROW_MAX` = 9 999 999, `rec_wide_ids` narrow at that largest ID, wide at 10 000 000 and for a
  material that sheds children; the narrow exit row (`6F12.6,2E13.6E2,J8,I5,E13.6E2`) of ID 9 999 999 splits on
  blanks into its 11 fields, of ID 10 000 000 into 10: the ID is printed against the field before it;
- a steady sweep's largest ID (`sweepIdTop`) on a material of two groups: 10 000 000 pinned in the second, no births:
  10 000 000, wide; 9 999 999 pinned in the first: narrow; 9 and 10 births over every rank (the count passed, none
  in the rank's own list) above a birthBase of 9 999 990: 9 999 999 narrow, 10 000 000 wide.

## Falsification

The wide layouts at `J8` and `2J10`: both rows fail, the ID in asterisks. The limit one higher (`idTop >
ID_NARROW_MAX + 1`): the rule at 10 000 000 fails. The loop over the groups dropped from `sweepIdTop`: both pinned
cases fail (0); the first group alone: the second group's 10 000 000 fails (3); the births left out: both birth cases
fail (9 999 990).
