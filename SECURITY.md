# Security policy

## What ReMeta touches

ReMeta reads the files you name (JSON, CSV or TSV) and treats their contents as
untrusted data. It never executes or evaluates input, and has no
dependencies. One command uses the network, and only when you run it:
`remeta retractions` sends each study's DOI to `api.crossref.org`, with a
User-Agent naming ReMeta and, only if you pass `--mailto`, the contact
address you give. Nothing else is sent, and no other command connects
anywhere.

It writes a file in three cases only, each named by you on the command line:

- `remeta template --output FILE`, which refuses to overwrite an existing file;
- `remeta check ... --html FILE`, which must end in `.html` and may not be one
  of the input files;
- `remeta retractions ... --write FILE`, which must be a new `.json` file.

The HTML report escapes every piece of text that came from an input file, and
its inline script inserts tooltip text with `textContent` only. It loads
nothing from the network.

## Reporting a vulnerability

If you find a way to make ReMeta read or write something it should not, run
code, or render input text as markup in the HTML report, please report it
privately:

- Use **Report a vulnerability** on the repository's
  [Security tab](https://github.com/guthib241/ReMeta/security), which opens a
  private advisory visible only to the maintainers.
- If that option is not available, open an issue saying only that you have a
  security report and would like a private channel. Please leave the details
  out of the public issue.

Include the ReMeta version (`remeta --version`), the command you ran, and a
minimal input file that shows the problem.

A wrong statistical answer is not a security issue, but it is the most
important kind of bug report here; use the "Wrong result" issue form for it.

## Supported versions

Fixes are made on the latest release. ReMeta is pre-1.0 and has no long-term
support branches.
