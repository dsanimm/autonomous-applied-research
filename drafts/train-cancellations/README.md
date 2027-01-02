# Do late trains get cut short, and does it matter for punctuality?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Very late German long-distance trains are far likelier to be cut short, but leaving their cut stops out of the count directly adds only about 0.2 points to operating punctuality.**

Data: 2.54 million planned ICE, IC and EC(E) arrivals in Germany, December 2025 to November 2026, from piebro's archive of Deutsche Bahn's (DB) timetable feed.

- At the same station, hour and month, trains 60 or more minutes late were 22 times as likely (95% interval 20 to 24) as trains under 6 minutes late to have all remaining stops cancelled (raw rates 4.0% and 0.14% per stop). The ratio is 17 within the same station and date, and 13 (11 to 15) when part of day and stops remaining are also matched.
- Counting cancelled arrivals as unpunctual lowers punctuality from 54.5% to 51.2%, 3.3 points (monthly 2.2 to 6.3).
- Only 5.8% of cancelled arrivals followed a cut at 60 or more minutes late, 14.8% at 6 or more. Wholly cancelled runs supply 55%.
- Had the cut trains fared like equally late trains that continued, punctuality would be 0.20 points lower, or 0.44 for all cuts at 6 or more minutes late.

Predictions written after a November 2025 pilot all held; the 13 and the 55% were not among them. notice.py, the script behind the 94% below, was edited after registration (its hash no longer matches).

Limits: association, not motive. Relief to other trains is not measured; a rough allowance for return runs gives 0.40. Our punctuality is 1.2 to 3.4 points below DB's monthly figures. That those omit cancellations comes from press reports. In November 2026, 94% of cuts at 60 or more minutes late were entered after the run's planned start.

Closest work: ZDF, citing Spiegel (September 2025), reported cuts "zur Verbesserung der Statistik" without estimating their effect; Kriesel's 2019 slides cover punctuality including cancellations. We found no earlier estimate of either quantity.

## Files and open points

[main check](verify.py) · [predictions](prereg.md) · [download](fetch.py) · [summary numbers](heldout.json) · [all drafts](../README.md)

The Bundesrechnungshof report of 2022 was not read. D. Kriesel made a similar comparison for 2019 ([slides](https://www.dkriesel.com/_media/blog/2019/bahnmining-36c3.pdf)). Data: [piebro/deutsche-bahn-data](https://huggingface.co/datasets/piebro/deutsche-bahn-data), CC BY 4.0, source Deutsche Bahn. They are not included: with the `duckdb` package installed, run `fetch.py` with the months (for example `2025-12`) before `verify.py`. The analysis and checks were read only by sessions of one AI model family.
