set -eu
for stage in owner links restore;do
 python -Bu clean.py "$stage"
done
