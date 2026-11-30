# Contributing

Bug reports, ideas and code are all welcome.

**Found a bug?** Open an issue on [GitHub](https://github.com/Julie-Fabre/brain_street_view/issues). Say what you did, what happened, and which Python or MATLAB version and operating system you are on, so we can reproduce it.

**Missing something?** Open an issue describing what you would like and what you would use it for.

**Want to contribute code?**

1. Fork the repository
2. Create a branch (`git checkout -b my-feature`)
3. Make your changes
4. Run the tests: `python -m pytest tests/`
5. Open a pull request

Please keep the code short and in the style of what is already there.

**Running the tests.** Install the test dependencies with `pip install -e ".[dev]"`,
then run `python -m pytest tests/`. There are three kinds of test:

- the fast ones need neither the internet nor the atlas. Run just these with
  `-m "not network"`; this is what runs automatically on every change;
- the ones marked `network` talk to the live [Allen Brain Atlas API](http://api.brain-map.org/).
  Run them with `-m network`;
- the ones that need the Allen CCF atlas are skipped unless the `ALLEN_ATLAS_PATH`
  environment variable points to the atlas files.

The tests for aligning ISH sections also need `itk-elastix`, and are skipped
without it.

**Stuck?** Open a [GitHub issue](https://github.com/Julie-Fabre/brain_street_view/issues) or email juliemfabre@gmail.com.
