# Circular Genome Viewer (CGV)

[![CGV version](https://img.shields.io/badge/pipeline%20version-1.0.0-red)]
[![The GNU General Public License, Version 3.0](https://img.shields.io/badge/license-GPL3-yellow.svg)](http://www.gnu.org/licenses/gpl-3.0.txt)

---

## Introduction
Upload a bacterial GenBank file and get a nice publication style circular map and cool stats including CDS on both strands, rRNA and tRNA, GC content and resistance genes. 

This tool works with [pyCirclize](https://github.com/moshi4/pyCirclize) and [Streamlit](https://github.com/streamlit/streamlit).

![Circular map of Salmonella enterica subsp. enterica serovar Typhi P-stx-12](docs/screenshot.png)

---

## Quick Start

* Online version:
[CGV app](https://circulargenomeviewer.streamlit.app/)


* Local version:

```bash
git clone https://gitlab.com/vtilloy/cgv.git
cd cgv
pip install -r requirements.txt
chmod u+x app.py
streamlit run app.py
```

---

## License

GNU General Public License v3.0 - see [LICENSE](LICENSE).

---

## Contributions

We welcome contributions to the tool. If such case you can do one of the following:
* Use issues to submit your questions 
* Fork the project, do your developments and submit a pull request
* Contact us (see email below) 

---

## Credits and support

Circular Genome Viewer (CGV) is a tool developed by [Valentin Tilloy](https://gitlab.com/vtilloy) (CHU Limoges: Centre National de Référence des Herpèsvirus / UF8843 Séquençage / UMR INSERM 1092).

For further information or help: **valentin.tilloy@unilim.fr**