#!/opt/anaconda3/envs/py312/bin/python
import json,os,sys
with open(os.environ['SIM_CAPTURE_PATH'],'a') as f:
    f.write(json.dumps({'suite':os.environ['SIM_SUITE'],'argv':sys.argv[1:],'program':os.path.basename(sys.argv[0])})+'\n')
