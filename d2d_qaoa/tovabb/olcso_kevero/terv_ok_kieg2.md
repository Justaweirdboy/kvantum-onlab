# Kiegészítés 2: utólagos, az alt1 M1-eredményének ismeretében

2026-12-01, 0 óra után.

**Az előre rögzített `star2`-helyettesítő nem használható.** A terv a P_id(star2) · [P_M1(alt1) / P_id(alt1)] szorzatot rögzítette, mert a szűk keret miatt csak egy változatnak jutott M1-futás.
- Feltevés volt, hogy az M1/ideális arány nagyjából változatfüggetlen. Az `alt1`-en ez nem teljesül:
  - az `alt1` aránya 0,232, a c_r4-é 0,157, közel azonos CZ-szám (809 és 840) mellett;
  - az `alt1` ideális P(opt)-ja alacsony (2,4%). A gyenge keverő eloszlása közelebb van a zaj okozta háttérhez, ezért az arány itt nem a zajt méri.
- A helyettesítő így a `star2`-nek a szándékoltnál sokkal többet ad (1,64%-ot jósol).

**Amit utólag hozzáteszek:**
1. **A `star2` valódi M1-futása** a 30 tesztpéldányon, ugyanazzal az úttal (`ok_run.py --m1-seeds … --kind star2`, 3 párhuzamos munkás). Ezt a 01:00 körüli erőforrás-engedély tette lehetővé.
2. **Érzékenység:** a helyettesítőt a c_r4 M1/ideális arányával is kiszámolom.

Mindkettőre a `terv_ok.md` döntési szabályát alkalmazom, és **utólagos** címkével közlöm. A terv szerinti (helyettesítős) `star2`-ítéletet is közlöm, a fenti hibájával együtt. Az `alt1` elsődleges ítéletén ez nem változtat.
