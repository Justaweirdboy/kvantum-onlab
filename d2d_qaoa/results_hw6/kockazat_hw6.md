# Az R1/R2 kockázata a rögzített jóslat szerint (beküldés előtt számolva, 2026-11-25 17:22 +0100)

A jóslat (predictions_hw6.json, SHA-256 2a2825c7…) rögzítése UTÁN, a beküldés ELŐTT számolva; nem része a hash-elt jóslatnak. Paraméteres újramintázás: példányonként a zajos szimuláció érvényes aránya és utószűrt P(opt)-ja (korrigálva vagy nem), opcionális példányszintű log-normális modellhiba, 2048 minta, 20 000 ismétlés; az ítélet a páros t 95% CI előjele.

```
korrekció=igen példányszintű modellhiba(sd)=0.00: R1: KM jobb 1.000, döntetlen 0.000, pen jobb 0.000; R2: KM jobb 1.000, döntetlen 0.000, pen jobb 0.000
korrekció=igen példányszintű modellhiba(sd)=0.15: R1: KM jobb 1.000, döntetlen 0.000, pen jobb 0.000; R2: KM jobb 0.973, döntetlen 0.027, pen jobb 0.000
korrekció=igen példányszintű modellhiba(sd)=0.30: R1: KM jobb 0.984, döntetlen 0.016, pen jobb 0.000; R2: KM jobb 0.700, döntetlen 0.300, pen jobb 0.000
korrekció=nem példányszintű modellhiba(sd)=0.00: R1: KM jobb 1.000, döntetlen 0.000, pen jobb 0.000; R2: KM jobb 0.815, döntetlen 0.185, pen jobb 0.000
korrekció=nem példányszintű modellhiba(sd)=0.15: R1: KM jobb 0.991, döntetlen 0.009, pen jobb 0.000; R2: KM jobb 0.579, döntetlen 0.421, pen jobb 0.000
korrekció=nem példányszintű modellhiba(sd)=0.30: R1: KM jobb 0.872, döntetlen 0.128, pen jobb 0.000; R2: KM jobb 0.303, döntetlen 0.697, pen jobb 0.000
```

Olvasat: az R1 a jóslat szerint szinte biztosan teljesül (megerősítő); az R2 a kockázatos szabály (30–100% a modellhibától függően); 'pen jobb' kimenetre egyik esetben sincs számottevő esély. A job-tagek a tulajdonos által utólag módosíthatók (qiskit_ibm_runtime: update_tags), tehát a tag nem szigorú harmadik feles bizonyíték.
