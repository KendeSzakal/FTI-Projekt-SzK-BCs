import csv
import json
from pathlib import Path
import subprocess
import sys

from matplotlib.font_manager import json_dump

R = 8.314
e = 2.718
pi = 3.142
SCRIPTREACTOR = Path(__file__).resolve().parent.parent / "Reaktor" / "Modell.py"

with open(SCRIPTREACTOR.resolve().with_name("Modell_conf.json"), "r", encoding="utf-8",) as f:
       parameters = json.load(f)
       rs = parameters["reakciok"]
       Res = parameters["RES"]
       del parameters 

with open(Path(__file__).resolve().with_name("TesztExport.txt"), "r", encoding="utf-8",) as f:
    rows = csv.reader(f,delimiter='\t')
    for row in rows:
        row = [value.replace(",", ".") for value in row]
        T = float(row[0])
        PP0s = [float(2000000), 0.0, 0.0, 0.0, 0.0]
        system_p = sum(PP0s)
        dV = ((float(row[2])/0.098959)/3600) * R * T / float(2000000)
        Vrea = float(row[1])
        inputvector = [T,dV,Vrea,PP0s,system_p,rs,Res]
        payload = json.dumps(inputvector)
        result = subprocess.run([sys.executable,str(SCRIPTREACTOR),"--programmaticargs",payload],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,)
        result.check_returncode()
        reaoutput = [float(line) for line in result.stdout.splitlines()]
        print(reaoutput[6]) #szelektivitás
 


   
