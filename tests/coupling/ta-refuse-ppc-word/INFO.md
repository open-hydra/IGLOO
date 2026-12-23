# ta-refuse-ppc-word

`[IGLOO-BC] parcels-per-cell = 1.5` in a time-accurate run: not an integer from 0 to 999999999, refused while
`input.ini` is read (`IGLOO: [IGLOO-BC] parcels-per-cell must be an integer from 0 to 999999999`), checked by
`tools/check_refusal.py`. A reader that
takes the key with a list-directed integer read accepts 1.5 as 1 and runs.
