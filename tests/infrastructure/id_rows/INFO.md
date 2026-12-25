# INFO — id_rows (a 64-bit parcel ID through a particle-file row)

A parcel ID is a 64-bit integer. A particle-file row is a list of reals: an ID column carries the ID's bits
(`transfer`), and `IGLOO_fmt`'s `Jw` prints them as `Iw` prints the integer. A material that sheds breakup children
writes its ID columns 20 characters wide (the plane file's ID and parent 2 × 20, `rec_id_layout(.true.)`); a
material that sheds none keeps 8 (the plane file's 10).

## Tests (`test_id_rows.f90`, ctest `test_id_rows`, labels `unit;infrastructure;output`)

The oracle is the compiler runtime's `Iw` of the same integer:

- `J20` of 2^60 + 1 and of −(2^63 − 1), exact;
- `J8` of 25025: the bytes of `I8` of 25025.0;
- `J8` of 123456789: asterisks, as `I8` prints it;
- `J20` of IDs whose bits are a subnormal (every ID below 2^52) or an Inf or NaN pattern (from
  0x7FF0000000000000 on), a signalling NaN included: a J slot is only copied and printed, so its bits survive;
- the witness that a real cannot carry such an ID: `I20` of real(2^60 + 1) prints asterisks;
- one exit row and one plane row of the wide layouts through `rec_push`, `rec_emit` and the text stream: ID
  100 100 100 101 and its parent 100 100 101 in full, no asterisk.

## Falsification

The wide layouts at `J8` and `2J10`: both rows fail, the ID in asterisks.
