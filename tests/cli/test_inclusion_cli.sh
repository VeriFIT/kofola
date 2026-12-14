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

# GFa cut off by --ABORT--: the part read before it is included in FGa
expect 2 "A aborted"                          "$K" "$D/gfa_abort.hoa" "$D/fga.hoa" --inclusion
expect 2 "B aborted"                          "$K" "$D/fga.hoa" "$D/gfa_abort.hoa" --inclusion
expect 2 "A aborted, then B in one stream"    sh -c "cat '$D/gfa_abort.hoa' '$D/fga.hoa' | '$K' --inclusion"
expect 1 "complement of an aborted automaton" "$K" "$D/gfa_abort.hoa" --complement

# errors outside the inclusion check proper also exit 2 (1 = "does not hold")
expect 2 "unknown option"                     "$K" "$D/fga.hoa" "$D/gfa.hoa" --inclusion --bogus
expect 2 "repeated --params key"              "$K" "$D/fga.hoa" "$D/gfa.hoa" --inclusion "--params=early_sim=yes;early_sim=no"
expect 2 "empty --params key"                 "$K" "$D/fga.hoa" "$D/gfa.hoa" --inclusion "--params==yes"
expect 2 "rejected nac-alg"                   "$K" "$D/fga.hoa" "$D/gfa.hoa" --inclusion --params=nac-alg=rank
expect 1 "unknown option, --complement"       "$K" "$D/fga.hoa" --complement --bogus
expect 1 "empty --params key, --complement"   "$K" "$D/fga.hoa" --complement "--params==yes"

exit $fail
