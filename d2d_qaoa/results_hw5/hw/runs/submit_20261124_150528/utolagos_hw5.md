# Ötödik futás: utólagos kiegészítő számítások (nem előre rögzített)

A kritikai review (F-2, K-1) nyomán. Az előre rögzített H1–H3 ítéletet nem változtatja meg.

| A KM − pen utószűrt átlagkülönbség (10 új példány) 95%-os intervalluma | érték |
|---|---|
| átlagkülönbség | 11,53 pont (példányok közti SD 3,05 pont) |
| csak shotzaj, rögzített példányok (az előre rögzített módszer) | [10,70; 12,38] |
| példány + shot bootstrap | [9,41; 13,66] |
| párosított t (n = 10) | [9,35; 13,71] |
| előjelpróba (KM > pen 10/10) | p = 0.0020 |

**Jóslatok a ±1,96 SE sávon kívül** (30 utószűrt jóslatból): a mért arány SE-jével 5, a jósolt arány SE-jével 8 (várható kb. 1.5).

- mért SE: cp_seq 1016 (z = +2,27), pen 1021 (z = +2,03), cp_seq 1029 (z = +2,49), cp_seq 1031 (z = +2,07), cp_seq 1032 (z = +2,47)
- jósolt SE: cp_seq 1016 (z = +2,51), pen 1019 (z = +2,29), pen 1021 (z = +2,71), cp_seq 1029 (z = +2,77), cp_seq 1031 (z = +2,21), cp_seq 1032 (z = +2,77), pen 1033 (z = +2,53), pen 1035 (z = +2,16)

**Gépidő (IBM lekérdezés, `usage_query.json`):** job dc2pj9ts2omc738cdalg: {'qpu_charge_time_seconds': 23, 'value': 0.373597, 'unit': 'resource_units', 'status': 'complete', 'details': [{'value': 0.373597, 'unit': 'resource_units', 'metric': {'id': 'caffe3ca-729c-5750-8777-df63bbf8bfd9', 'value': 23}}]}; keret: {'usage_consumed_seconds': 310, 'usage_consumed_ru': 5.010996, 'usage_period': {'start_time': '2026-10-27T15:01:35.507Z', 'end_time': '2026-11-24T15:01:35.507Z'}, 'usage_limit_seconds': 600, 'usage_limit_ru': 10, 'usage_limit_reached': False, 'usage_remaining_seconds': 290}.
