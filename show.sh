#!/bin/bash
#
# Run the simulation on a configuration, plot its epidemic curves and show
# them.
#
#   ./show.sh quick.conf             run it, plot it, open the plot
#   ./show.sh quick.conf --log       logarithmic y axes
#   ./show.sh quick.conf --no-show   write the files and open nothing
#
# The CSV and the PNG are named after the configuration and left in the
# current directory, as output-quick.csv and output-quick.png, so that a run
# worth keeping is still there afterwards.

set -euo pipefail

root=$(cd "$(dirname "$0")" && pwd)

usage() {
	echo "usage: ${0##*/} <configuration.conf> [--log] [--no-show]" >&2
	exit 2
}

conf=
plot_args=()
show=yes
for arg in "$@"; do
	case $arg in
	--log) plot_args+=(--log) ;;
	--no-show) show=no ;;
	-h | --help) usage ;;
	-*)
		echo "${0##*/}: unknown option $arg" >&2
		usage
		;;
	*)
		if [ -n "$conf" ]; then
			echo "${0##*/}: more than one configuration given" >&2
			usage
		fi
		conf=$arg
		;;
	esac
done

if [ -z "$conf" ]; then
	usage
fi
if [ ! -r "$conf" ]; then
	echo "${0##*/}: cannot read $conf" >&2
	exit 1
fi

# An absolute path, so that the configuration is still found after the build
# step changes directory.
conf=$(cd "$(dirname "$conf")" && pwd)/$(basename "$conf")
name=$(basename "$conf" .conf)
csv=output-$name.csv
png=output-$name.png

if ! python3 -c 'import pandas, matplotlib' 2>/dev/null; then
	echo "${0##*/}: plotting needs pandas and matplotlib" >&2
	echo "  sudo apt install python3-pandas python3-matplotlib" >&2
	exit 1
fi

# Cheap when nothing has changed, and it keeps the binary from going stale.
echo "building"
(cd "$root" && go build -o fmd .)

echo "running $name"
start=$SECONDS
"$root/fmd" "$conf" >"$csv"
echo "  $((SECONDS - start))s, $(($(grep -vc '^#' "$csv") - 1)) rows, $(du -h "$csv" | cut -f1)"

python3 "$root/plot_curves.py" "$csv" -o "$png" "${plot_args[@]}"

if [ "$show" = no ]; then
	exit 0
fi
if [ -z "${DISPLAY:-}" ] && [ -z "${WAYLAND_DISPLAY:-}" ]; then
	echo "no display to show $png on"
	exit 0
fi

# xdg-open hands the file to whatever the desktop prefers and returns at
# once; the others are viewers in their own right and wait to be closed.
for viewer in xdg-open display eog feh gwenview open; do
	if command -v "$viewer" >/dev/null; then
		exec "$viewer" "$png"
	fi
done
echo "no image viewer found; the plot is in $png" >&2
exit 1
