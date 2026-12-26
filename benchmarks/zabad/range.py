import concurrent.futures,os,subprocess,sys,tempfile
url,path,total=sys.argv[1:]
total=int(total)
step=128*1024**2
def fetch(start):
    end=min(total,start+step)-1
    marker=path+'.'+str(start)+'.ok'
    if os.path.exists(marker): return
    with tempfile.TemporaryDirectory(dir='archives') as td:
        h=td+'/header'
        data=td+'/data'
        subprocess.run(['curl','-fsSL','--retry','5','--max-time','900','--range',f'{start}-{end}','-D',h,'-o',data,url],check=True)
        if f'content-range: bytes {start}-{end}/{total}' not in open(h).read().lower() or os.stat(data).st_size!=end-start+1:
            raise ValueError(start)
        with open(data,'rb') as src,open(path,'r+b',buffering=0) as out:
            out.seek(start)
            while b:=src.read(1048576):
                if out.write(b)!=len(b): raise IOError(start)
            os.fsync(out.fileno())
        open(marker,'x').close()
        print(start,flush=True)
if not os.path.exists(path):
    with open(path,'xb') as f: f.truncate(total)
with concurrent.futures.ThreadPoolExecutor(4) as pool:
    list(pool.map(fetch,range(0,total,step)))
