"""Produce or check a short, read-only administrative status handoff.

Run 'query ROLE JOB' locally and send that output to the NERSC operator's
login shell. Feed the one-line reply to 'record ROLE JOB' locally. Only
digests, counts and times are passed. This utility does not connect to any
server, submit work, overwrite receipts or delete anything.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import runpy
import sys
import time

ROLES=['pilot','post-pilot','remaining','post-remaining']
HERE=Path(__file__).resolve()
PROGRAM=sha256(HERE.read_bytes()).hexdigest()
HEX=re.compile(r'[a-f0-9]{64}')


def query(role,job):
    # Read only small existing administrative records and application log.
    # Bind the exact successful parent to the same signed scientific read.
    return ("role="+role+"\njob="+job+"\n"+r"""
set -euo pipefail
cd "$PSCRATCH/deep-proper-motion/v2.23"
test "$PWD" = "$(pwd -P)"
for p in private_jobs.txt receipts/cold.json "$job.log"; do
    test -f "$p" && test -O "$p" && test ! -L "$p" || exit 1
done
digest() { sha256sum | awk '{print $1}'; }
registered=$(digest < private_jobs.txt)
ids=$(awk '$1 !~ /^[0-9]+$/ || seen[$1]++ {exit 1} {print $1}' private_jobs.txt | paste -sd,)
test -n "$ids"
account=$(sacct -XPn -j "$ids" -o jobidraw,state,restarts)
n=$(printf '%s\n' "$account" | awk -F'|' -v ids="$ids" -v job="$job" '
BEGIN {n=split(ids,a,",");for(i=1;i<=n;i++) wanted[a[i]]=1}
!($1 in wanted) || seen[$1]++ || $3 !~ /^0$/ || NF!=3 {bad=1}
$2 !~ /^(COMPLETED|FAILED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|CANCELLED( by [0-9]+)?)$/ {bad=1}
$1==job && $2=="COMPLETED" {ok=1}
END {if (bad || !ok || NR!=n) exit 1; print n}')
cold=$(digest < receipts/cold.json)
log=$(digest < "$job.log")
stamp=$(stat -c %Y "$job.log")
awk -v sig="$cold" '($1=="COLD_OK" && $2==sig) || ($1=="B_OK" && $3==sig) ||
    ($1=="POST_OK" && $3==sig) {ok=1} END {exit !ok}' "$job.log"
test "$log" = "$(digest < "$job.log")"
queue=$(squeue -rh -u "$USER" -o '%i|%j|%T|%Z')
test -z "$queue"
test "$registered" = "$(digest < private_jobs.txt)"
printf '%s %s %s %s %s %s %s %s %s %s\n' "$role" "$(printf %s "$job" | digest)" \
       "$cold" "$log" "$stamp" "$n" "$registered" "$(printf %s "$account" | digest)" \
       "$(printf %s "$queue" | digest)" "$(date +%s)"
""")


def parse(text,role,job,expected,minimum,now):
    if len(text.splitlines())!=1:
        raise ValueError('one complete raw status reply required')
    mode,parent,cold,log,stamp,count,registry,account,queue,epoch=text.split()
    if (mode!=role or parent!=sha256(job.encode()).hexdigest() or cold!=expected or
            not all(HEX.fullmatch(v) for v in (parent,cold,log,registry,account,queue)) or
            len({parent,cold,log,registry,account,queue})!=6 or
            queue!=sha256(b'').hexdigest() or int(count)<1 or
            not minimum<int(stamp)<=int(epoch) or not 0<=now-int(epoch)<120):
        raise ValueError('terminal state, job digest or cold result not established')
    return dict(role=role,parent=parent,cold=cold,terminal=True,relevant_active=0,
                relevant_pending=0,retry=0,observed_ns=int(epoch)*10**9,log_mtime=int(stamp),
                log_hash=log,parents=int(count),job_register=registry,accounting=account,
                queue_hash=queue,status_sha=sha256(text.encode()).hexdigest(),builder=PROGRAM)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('operation',choices=['query','record'])
    cli.add_argument('role',choices=ROLES)
    cli.add_argument('job')
    a=cli.parse_args()
    if not re.fullmatch(r'[1-9][0-9]{3,16}',a.job):
        cli.error('one completed Slurm parent number required')
    if a.operation=='query':
        print(query(a.role,a.job))
        return
    status=sys.stdin.read(2049)
    if len(status)>2048:
        raise ValueError('unexpected scheduler reply')
    m=runpy.run_path(str(HERE.with_name('v223-mac-apply.py')))
    m['mod']['setup']()
    k=a.role.removeprefix('post-')
    minimum=0
    if a.role.startswith('post-'):
        minimum=m['read']('completed-'+k)['when']//10**9
    evidence=parse(status,a.role,a.job,m['read']('B-joined')['proof']['cold'],minimum,time.time())
    signature=sha256(m['guard'].encoded(evidence)+b'\n').hexdigest()
    path=m['log']/('handoff-'+a.role+'-'+signature+'.json')
    m['stamp'](path,evidence)
    m['require'](m['digest'](path)==signature,'receipt changed')
    print(signature)


if __name__=='__main__':
    main()
