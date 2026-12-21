#!/usr/bin/env bash
# mklib.sh index.html out.js : the game's script up to its self-test
awk '/^<script>$/{f=1;next} /^<\/script>$/{if(f)f=0} f' "$1" | python3 -c "
import sys;s=sys.stdin.read();i=s.index(\"if(typeof document==='undefined'){ // self-test under node\");sys.stdout.write(s[:i])" > "$2"
