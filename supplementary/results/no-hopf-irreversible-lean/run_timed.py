import subprocess, sys, time, resource
t=time.time(); r=subprocess.run(sys.argv[1:], capture_output=True, text=True)
print('exit', r.returncode, 'secs %.1f' % (time.time()-t), 'maxrss MB', resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss//1024)
print(r.stdout[-3000:], r.stderr[-2000:])
