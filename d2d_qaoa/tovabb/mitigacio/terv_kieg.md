# A terv kiegészítése: a hash után hozott döntések (utólagos közzététel)

A `terv.md`-t (SHA-256 `73b36de3…0958`) nem módosítottam. Az alábbiak a hash után, a szkript írása közben vagy után dőltek el. Egyik sem érinti az elsődleges becslőt, a mátrixot vagy a szabályokat.

- **A c8 a 6,25%-hoz a 8q3-ban és a 8q4-ben (T5).**
  - A terv csak annyit rögzített, hogy az összevetés leíró. A határt én választottam: a 8q2 D1-ének szabálya, egyoldali 95%-os t, df = N − 1.
  - Ezeken a futásokon alapvonal-döntés nem volt.
- **Hibakereső futás.** A végleges futás előtt egy próbafutás ment B = 20 bootstrap-replikációval (`MITIG_B_DEBUG` környezeti változó), hogy a kód és a táblák működjenek. A pontbecslések ebben ugyanazok voltak, csak a bootstrap-arányok voltak zajosabbak.
  - Láttam már a 8q2 D1 korrigált címkéjét („TELJESÜL”, a 20 replikáció 65%-ában); ennek alapján a módszeren nem változtattam.
  - A végleges futás B = 2000-rel, a rögzített maggal ment.
- **Az intervallumok a 10. futáson és a horgonyon.**
  - A kardiagnosztika CI-je (T3, T6) kétoldali 95%-os z, a lineáris becslő lövészaj-varianciájával. N = 3 és N = 1 mellett t-intervallum nem értelmes; a 10. futás saját terve is lövészajjal számolt.
  - A V1 (vetítés) változatban a 10. futás z-próbái ugyanezt a lineáris varianciát használják (közelítés).
- **Megjelenítés.**
  - A T4 a bootstrap-arányt a korrigált és a nyers címkéhez képest is mutatja.
  - A tervben nem rögzített leíró kiegészítések, tisztán tájékoztató jelleggel:
    - a negatív kvázitömeg;
    - a c8/másik kar arány;
    - a > 6,25% példányszám.
