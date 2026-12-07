# apps/

## beagle.jar

`beagle.jar` is **Beagle 4.1**, version `beagle.27Jan18.7e1.jar`, by Brian L. Browning (University of Washington). `MonopogenLite` needs Beagle 4.1 because later versions (5.x) no longer have the `gl=` option for genotype likelihoods.

- Source: <https://faculty.washington.edu/browning/beagle/beagle.27Jan18.7e1.jar> (Beagle 4.1 page: <https://faculty.washington.edu/browning/beagle/b4_1.html>)
- Size: 330,704 bytes
- SHA-256: `6c94610b278fc108c3e80b1134226911be1fc92b7d378ba648ac3eb97c5a3207` (also in [`beagle.jar.sha256`](beagle.jar.sha256))
- Licence: Beagle is free software released under the GNU General Public License, version 3 (GPLv3); the full text is in [`COPYING`](COPYING) (from <https://www.gnu.org/licenses/gpl-3.0.txt>). It is included here unchanged, so that `MonopogenLite` works out of the box; the MIT licence of `MonopogenLite` does not apply to it.

Check the jar:

```bash
cd apps && shasum -a 256 -c beagle.jar.sha256
```

`MonopogenLite germline` also checks it and logs a warning if `beagle.jar` in `--app-path` is a different file.

Citation: B L Browning and S R Browning (2016). Genotype imputation with millions of reference samples. *Am J Hum Genet* 98:116-126. doi:10.1016/j.ajhg.2015.11.020
