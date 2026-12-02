# A büntetőtagosnak kedvező szabály a bővített λ-rácson (12 qubit, 30 tesztpéldány, ideális szimuláció)

A (Δγ, Δβ, λ) hármast a 10 kiválasztó példány átlagos P(opt)-ja választja (`nyers`), illetve az átlagos P(opt | érvényes) (`utószűrt`); a KM-et ugyanezzel a szabállyal. λ-rács: γmax+1, 1,5 / 2 / 3 / 1,0 / 0,75 / 0,5 · γmax. Előzmény: `review_v3/r5_penfair.py` (ugyanez a régi, négyelemű rácson).

| r | szabály | büntetőtagos: λ | nyers P(opt) | utószűrt | érvényes | KM nyers (= utószűrt) | KM/pen nyers | KM/pen utószűrt |
|---|---|---|---|---|---|---|---|---|
| 3 | nyers | 1gmax | 1,6% | 4,6% | 35,6% | 16,1% | 9,7× | 3,5× |
| 3 | utószűrt | 0,5gmax | 1,0% | 11,6% | 8,7% | 16,1% | 16,4× | 1,4× |
| 4 | nyers | 0,75gmax | 3,3% | 8,3% | 40,8% | 18,5% | 5,6× | 2,2× |
| 4 | utószűrt | 0,5gmax | 3,1% | 15,0% | 21,4% | 18,5% | 6,0× | 1,2× |
| 6 | nyers | 0,5gmax | 8,4% | 18,4% | 46,8% | 24,0% | 2,9× | 1,3× |
| 6 | utószűrt | 0,5gmax | 5,4% | 25,5% | 21,4% | 24,0% | 4,5× | 0,9× |
| 8 | nyers | 0,5gmax | 11,3% | 21,2% | 54,5% | 28,4% | 2,5× | 1,3× |
| 8 | utószűrt | 0,5gmax | 9,9% | 29,0% | 34,1% | 28,4% | 2,9× | 1,0× |
| 12 | nyers | 0,5gmax | 16,0% | 29,1% | 56,3% | 37,4% | 2,3× | 1,3× |
| 12 | utószűrt | 0,5gmax | 12,4% | 31,9% | 38,7% | 37,4% | 3,0× | 1,2× |

Futásidő: 373 s (folytatott futásnál csak az új rész).
