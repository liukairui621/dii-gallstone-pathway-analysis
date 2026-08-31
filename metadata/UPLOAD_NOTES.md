# GitHub upload notes

Create an empty public repository named `dii-gallstone-pathway-analysis` under the account `liukairui621`. Do not initialize it with a README, license, or `.gitignore`, because those files are already present locally.

Then run from PowerShell:

```powershell
cd path/to/dii-gallstone-pathway-analysis
git init
git branch -M main
git add .
git commit -m "Initial public reproducibility release"
git remote add origin https://github.com/liukairui621/dii-gallstone-pathway-analysis.git
git push -u origin main
```

Before pushing, confirm that `metadata/PUBLIC_RELEASE_AUDIT.txt` reports no local paths, credentials, or serialized participant-level objects.
