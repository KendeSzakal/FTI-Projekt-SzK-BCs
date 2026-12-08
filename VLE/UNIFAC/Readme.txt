Futtatás:
powershell a VLE mappából:

python -m pip install -r UNIFAC/requirements.txt
python UNIFAC/VLECalc.py --pressure 101325 --t-min 0 --t-max 80 --points 41 --temperatures -5 25 70 --output UNIFAC_test.csv


A feladat által kért összehasonlításhoz adatsor:

python UNIFAC/VLECalc.py --pressure 101325 --temperatures 12 20 30 40 50 --output UNIFAC.cs

Bemenetek:

--pressure 101325

[Pa]

--t-min 0 --t-max 100 --points 100

[°C][°C][-]
pontosan points darab adapontot ad vissza egyenletesen elosztva a zárt tartományon.

--Temperatures 10 20 30

[°C]

módon konkrét pontokat kiszámoltathatsz vele.
ha együtt van használva fentebbi tartománnyal, a pontszámba beleszámítanak és lecserélik a legközelebbi T pontot.

--output filenév.csv
adatokat kiírja CSV fileba, oszlopai T [°C] x1 [-] y1 [-]
1. komponens a VCM
(decimálisok értelemszerűen pontokkal vessző helyett)

egyben pl.: UNIFAC/VLECalc.py --pressure 101325 --t-min 0 --t-max 100 --points 100 --output UNIFAC_test.cs
vagy:       UNIFAC/VLECalc.py --pressure 101325 --temperatures 12 20 30 40 50 --output UNIFAC_test.cs

A modell kis nyomást feltételez.
Az alábbi alakú:
P = x1 * gamma1(T, x) * Psat1(T) + (1 - x1) * gamma2(T, x) * Psat2(T)
y1 = x1 * gamma1(T, x) * Psat1(T) / P

A pontos LLM írta dokumentáció a Readme_Long.md-ben van.
