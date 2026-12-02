# 8q2: a terv kiegészítése — az (a) erőtábla és a jóslat összefoglalója

Ez a fájl a `terv_8q2.md` (SHA-256 `566b57232f6163a48743d757f1d2b90777dc606777c18cb0b317b58773591683`) kiegészítése. A terv szerint a jóslat UTÁN, minden 8q2-hardveradat ELŐTT készült; a döntési szabályokat, a példányokat és a lövésszámot nem változtatja. A hash-e a `terv_8q2_kieg.sha256`-ban és a `predictions_8q2.json`-ban.

## A jóslat összefoglalója (M1, a 10. futás kalibrációja, a csomag pontos áramkörein)

| kar | példányátlag, nyers P(opt) | szórás a példányok között | > 6,25% | érvényes arány | ideális P(opt) |
|---|---|---|---|---|---|
| `c8_r3` | 7,41% | 1,20 pont | 72/86 | 76,5% | 14,4% |
| `a12_r3` | 4,37% | 0,80 pont | 0/86 | 36,4% | 14,4% |
| c8 − a12 | 3,04 pont | 0,68 pont | 86/86 pozitív | – | 0 (azonos) |

Horgony (1013, c8): M1 8,76%, a 10. futásban mért 10,12%.

Előre kimondva (a terv szerint): a 10. futás horgonyain az M1 a c8 érvényes arányát kb. 7 ponttal túlbecsülte, a példányok közti szórást alábecsülte (≈ 1,4 vs 2,7 pont). Az érvényes arányra szóló jóslatot ezért felülről torzítottnak, a szórást alulról torzítottnak tekintem.

## Az (a) erőtábla (σ = az M1-jóslat szórása az új 86 példányon: 1,20 pont)

| N | lövés / kar / példány | erő, μ = 6,8% | 7,25% | 7,7% | MEGBUKIK esélye, 6,8% |
|---|---|---|---|---|---|
| 16 | 3920 | 51% | 91% | > 99% | 0,047% |
| 24 | 2608 | 64% | 98% | > 99% | 0,013% |
| 32 | 1952 | 74% | 99% | > 99% | 0,004% |
| 48 | 1296 | 85% | > 99% | > 99% | 0,001% |
| 64 | 976 | 91% | > 99% | > 99% | 0,000% |
| 80 | 784 | 95% | > 99% | > 99% | 0,000% |
| 86 **(választott)** | 720 | 95% | > 99% | > 99% | 0,000% |

A (b) (hardveres, 3 példány) és a (c) (köztes) tábla a `terv_8q2.md`-ben; a választott elrendezésnél a (b) a legóvatosabb.
