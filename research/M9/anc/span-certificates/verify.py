from pathlib import Path
import json,subprocess,sys
here=Path(__file__).resolve().parent
for script,result in [('replay.py','replay_result.json'),('microscopic_three.py','microscopic_result.json'),('nonphysical_box.py','box_result.json')]:
    proc=subprocess.run([sys.executable,'-B',script],cwd=here,check=True,capture_output=True,text=True)
    assert json.loads(proc.stdout)==json.loads((here/result).read_text(encoding='utf-8-sig')),script
    print(script,proc.stdout.strip())
