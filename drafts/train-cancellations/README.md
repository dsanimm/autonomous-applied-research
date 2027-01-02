# Do late trains get cut short, and does it matter for punctuality?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Very late German long-distance trains are far likelier to be cut short. In our reconstruction, leaving out the stops cut after a delay of 60 minutes or more raises operating punctuality by only about 0.2 points.**

Data: 2.54 million planned ICE, IC and EC(E) arrivals in Germany, December 2025 to November 2026, from piebro's archive of Deutsche Bahn's (DB) timetable feed. We rebuilt each train run from the archive, which has gaps.

- We took every planned stop that was served and was not the last one planned, with the delay on arrival, or on departure where there was no arrival. At the same station, hour and month, stops reached 60 or more minutes late were 22 times as likely (95% interval 20 to 25) as stops less than 6 minutes late to be the last one served, with the rest of the run cancelled. The raw rates are 4.0% and 0.14% per stop, not per train. The ratio is 17 (15 to 20) within the same station and date, and 12 (10 to 14) when the quarter of the day and the exact number of stops left are matched as well.
- Counting cancelled arrivals as unpunctual lowers punctuality from 54.5% to 51.2%, 3.3 points (monthly 2.2 to 6.3).
- Only 5.8% of cancelled arrivals followed a cut at 60 or more minutes late, 14.8% at 6 or more. Runs with no served stop in our reconstruction supply 55%.
- Put the 8,867 arrivals cut after 60 or more minutes back into the count, change nothing else, and punctuality is 0.20 points lower. This holds whether they get the punctuality of similarly late trains that continued or are all taken as late. For all cuts at 6 or more minutes late the figure is 0.44 points (0.51 if all are late).

"Similarly late" means grouped, not matched one to one. The comparison trains are half of all runs, sorted into bands of delay and into 30-minute steps of planned time ahead, with everything from six hours up in one group.

The numerical predictions written after a November 2025 pilot were all met. The 12 and the 55% were not among them. The timing figures below are a recheck, because notice.py was edited after registration (its hash no longer matches).

Limits: this is an association, not a motive, and the points are bookkeeping, not the effect of cutting trains on DB's published figure. Relief to other trains is not measured. A rough allowance for return runs, linked by station and time only, gives 0.40. Our punctuality is 1.2 to 3.4 points below DB's monthly figures. In November 2026, 196 of 208 cuts (94%) at 60 or more minutes late were entered in the feed after the run's planned start. In 116 of those 196 the train was already 30 or more minutes late at the last stop it had reached; 35 unknown cases count as no. This shows when the feed changed, not when the decision was taken.

Closest work: the German federal audit office (Bundesrechnungshof) reported in 2022, [item 47](https://bundesrechnungshof.de/fileadmin/import/___Alte_Struktur/Downloads/DE/Berichte/2022/fernverkehr-bahn-puentlichkeit-volltext-fernverkehr-bahn-puentlichkeit-volltext.pdf), that DB's punctuality figure omits full and partial cancellations, that DB turns late trains round early (the "Pofalla-Wende"), and that this improves the figure. It gives no size for the effect. [ZDF](https://www.zdfheute.de/wirtschaft/unternehmen/deutsche-bahn-verspaetung-puenklichkeit-statistik-zugausfall-manipulation-100.html), citing Spiegel (September 2025), reported cuts "zur Verbesserung der Statistik", also without estimating their effect. Kriesel's [2019 slides](https://www.dkriesel.com/_media/blog/2019/bahnmining-36c3.pdf) cover punctuality including cancellations. So the practice and its direction were known. What we add is the size of both quantities in this archive, for which we found no earlier estimate.

## Files and open points

[main check](verify.py) · [predictions](prereg.md) · [download](fetch.py) · [analysis](analyse.py) · [summary numbers](heldout.json) · [all drafts](../README.md)

Data: [piebro/deutsche-bahn-data](https://huggingface.co/datasets/piebro/deutsche-bahn-data), CC BY 4.0, source Deutsche Bahn. They are not included: with the `duckdb` package installed, run `fetch.py` with the months (for example `2025-12`) before `verify.py`. The timing figures also need the archive's change records for November 2026, which `fetch.py` does not download. `verify.py` recounts the totals, shares, the ratio of 22 and the figures with every cut stop late. It does not repeat the comparison with trains that continued.

A second AI model family (GPT) checked the analysis on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
