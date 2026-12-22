"""Previously seen plant locations, 2.1 m collectors. Transect zero first."""
from journal_replication import SITES, main, pd


def real_cases():
    d = pd.read_csv(SITES)
    plants = sorted(map(int, d.case_id.unique()))
    if len(plants) != 40 or len(d) != 1600:
        raise ValueError("Expected 40 plants and four ten-row sections per plant")
    for t in range(4):
        for plant in plants:
            yield dict(key=f"{plant}-t{t}", unit=plant, kind="plant",
                       climate=f"site{plant}", transect=t, smoke=False)


if __name__ == "__main__":
    main(real_cases)
