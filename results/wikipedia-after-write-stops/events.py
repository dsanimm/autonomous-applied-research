from datetime import datetime, timedelta
# date -> scheduled hour (UTC), from wikitech Switch_Datacenter
DEV = {"2016-04-19":14,"2016-04-21":14,"2017-04-19":14,"2017-05-03":14,"2018-09-12":14,"2018-10-10":14,
       "2020-09-01":14,"2020-10-27":14,"2021-06-29":14,"2021-09-14":14,"2023-03-01":14,"2023-04-26":14,
       "2023-09-20":14,"2024-03-20":14,"2024-09-25":15}
HELD = {"2025-03-19":14,"2025-09-24":15,"2026-03-25":15,"2026-10-28":15}
ALL = {**DEV, **HELD}
WEEKS = (-3,-2,-1,1,2,3)
PRE, POST = 70, 125          # minutes around the scheduled hour
def days(e):
    d = datetime.strptime(e, "%Y-%m-%d")
    out = [(0, e)]
    for w in WEEKS:
        x = (d + timedelta(days=7*w)).strftime("%Y-%m-%d")
        if x not in ALL and x < "2026-11-30": out.append((w, x))
    return out
