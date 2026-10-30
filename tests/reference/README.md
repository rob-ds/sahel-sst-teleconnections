# Test references

`manuscript_numbers.csv` holds the numbers the manuscript quotes, one per row: `id`, `description`,
`value`, `tolerance`. `tests/test_manuscript_numbers.py` recomputes them through
`scripts/manuscript_numbers.py` and fails when one no longer rounds to the quoted value.

The tolerance is half a unit of the quoted last decimal. Counts are exact, and a value that rounds
to zero must also keep its sign.

To regenerate the reference after an intended change of a result:

```bash
python scripts/manuscript_numbers.py --write
```

The groups skip when `data/interim` is absent, and `undefined_precip` also needs the raw GPCC
files, so check the skip count as well as the failures.
