set -eu
cd "$k"
(cd kit && sha256sum -c SHA256SUMS)
mkdir -p "$v"/{public,attr,storage}
pids=""
for f in groups_pilot fields_pilot zero_probe probe inventory;do
 /usr/bin/time -f '%e s RSS %M KiB' python -Bu "$f.py" > "$v/$f-$SLURM_JOB_ID.txt" 2>&1 & pids="$pids $!"
done
res=0;for i in $pids;do wait "$i"||res=1;done
exit "$res"
