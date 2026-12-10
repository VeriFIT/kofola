#!/bin/bash
# CLI tests of the input handling of --inclusion (#52)
# usage: test_inclusion_cli.sh <kofola binary> <test data dir>
K=$1
D=$2
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
: > "$TMP/empty.hoa"
echo garbage > "$TMP/bad.hoa"
fail=0

# expect <exit code> <description> <command...>
expect() {
	local want=$1 desc=$2; shift 2
	"$@" > "$TMP/out" 2>&1
	local got=$?
	if [ "$got" -ne "$want" ]; then
		echo "FAIL: $desc: exit code $got, expected $want"; sed 's/^/    /' "$TMP/out"; fail=1
	else
		echo "ok: $desc"
	fi
}

expect 0 "two files, inclusion holds"         "$K" "$D/fga.hoa" "$D/gfa.hoa" --inclusion
expect 1 "two files, inclusion does not hold" "$K" "$D/gfa.hoa" "$D/fga.hoa" --inclusion
expect 0 "A and B in one stream"              sh -c "cat '$D/fga.hoa' '$D/gfa.hoa' | '$K' --inclusion"
expect 1 "B and A in one stream"              sh -c "cat '$D/gfa.hoa' '$D/fga.hoa' | '$K' --inclusion"
expect 2 "one automaton only"                 "$K" "$D/n1.hoa" --inclusion
expect 2 "one automaton on stdin"             sh -c "'$K' --inclusion < '$D/n1.hoa'"
expect 2 "empty A"                            "$K" "$TMP/empty.hoa" "$D/n1.hoa" --inclusion
expect 2 "empty B"                            "$K" "$D/n1.hoa" "$TMP/empty.hoa" --inclusion
expect 2 "syntax error"                       "$K" "$TMP/bad.hoa" "$D/n1.hoa" --inclusion
expect 2 "three files"                        "$K" "$D/n1.hoa" "$D/n1.hoa" "$D/n1.hoa" --inclusion

exit $fail
