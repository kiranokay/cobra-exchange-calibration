#!/bin/zsh
set -eu
cd -- "${0:A:h}"
for interpreter in .venv/bin/python python3.13 /Library/Frameworks/Python.framework/Versions/3.13/bin/python3 python3; do
    if "$interpreter" -c 'import cobra, streamlit, libsbml' >/dev/null 2>&1; then
        exec "$interpreter" -m streamlit run app.py --server.address 127.0.0.1 --server.headless false
    fi
done
echo "Install the packages using the setup steps in README.md, then open this launcher again."
read -r '?Press Return to close.'
