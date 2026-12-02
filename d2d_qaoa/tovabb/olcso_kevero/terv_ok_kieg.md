# Terv-kiegészítés (terv_ok.md mellé)

2026-11-30. Az `ok_run.py --all` futása közben írtam, mielőtt bármelyik M1-számát elolvastam volna; utána hash-eltem (`terv_ok_kieg.sha256`). A `terv_ok.md` döntési szabálya nem változik. Ezek leíró kiegészítések, illetve az érvényességet feltételhez kötik.

**K1. Útvonalazás-szkennelés** (csak transpile, `ok_route.py`):
- Egy tesztpéldányon (az első, seed 1010) három kart nézek: a c_r4-et (`seq`), az `alt1`-et (a hangolt rámpájával) és a d_r4-et. A CZ-szám a példánytól nem függ (`bontas.json`).
- Mindegyiket kétféle elrendezéssel fordítom, mindkettőt 300 transpile-seeddel:
  - rögzítve a saját tm1-elrendezésükre;
  - szabad elrendezéssel (SABRE a 12-es gyűrűn).
- Közlöm a minimumot és az eloszlást.
- Mellé teszem a lineáris swap-hálózat korlátját: 66 · 3 CZ/réteg, plusz a keverő.
- **Ha a legjobb talált CZ-szám a két karon eltérően javul,** a `terv_ok.md` 15 forgatókönyvét leíró jelleggel arra az esetre is kiszámolom, ha mindkét kar a legjobb talált CZ-számon fut. Ehhez:
  - az M1 P(opt)-ot exp(−κ·ΔCZ)-vel skálázom;
  - a κ-t a meglévő M1-sorokból becsülöm: c r = 3 és c r = 4, illetve az `alt1` és a c_r4 M1/ideális arányából, egyformán mindkét karra;
  - a h_c a CZ-függésen keresztül változik.

  Ez nem elsődleges ítélet. Megmutatja, hogy egy azonos útvonalazási javulás a KM-nek kedvez-e, mivel a h_c a CZ-vel nő, a h_d lapos.

**K2. Az M1-út reprodukciója.** Az `ok_run.m1_row`-t a `seq` keverővel és a tm1-rámpával lefuttatom két tesztpéldányon (1010, 1011), és összevetem a `noisy2_T4_4.json` c r = 4 soraival.
- Feltétel: |Δ p_opt_raw| ≤ 1·10⁻⁴.
- Ha nem teljesül, az `alt1` ítéletét „érvénytelen (az M1-út nem reprodukál)” címkével közlöm.

**K3. KAK-táblázat** (`ok_kak.py`): hány CZ kell a 3 szintű keverőváltozatokhoz.
- Változatok: `seq`, pontos K3 (= pontos gyűrű), pontos csillag (elutasítás-középpontú és 0. csatorna-középpontú), egyátmenetes Ta, Tb, Tab, valamint Ta·Tb egy kapuba vonva.
- Mindegyiket a |11⟩ fázisának 0, π/2 és π értékével nézem, több β-nál.

**K4. A rámpa széle.** Ha a `ramps.json`-ban egy változatnál `interior = False`, vagy a β a tartomány tetején van, azt korlátként közlöm. Újrahangolás nincs, mert a terv rögzítette a keresést.

**K5. Ismert aszimmetria.** Az `alt1` a nagyobb β-jú rétegeket (1. és 3.) a 0. csatorna átmenetére adja. Erről csak egy mondat lesz; a tükrözött változatot nem futtatom.
