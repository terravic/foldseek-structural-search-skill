# Cookie and Local Storage Policy

> **DRAFT — REQUIRES LEGAL REVIEW**
> This document is a template prepared for maintainer review and does not constitute legal advice. Replace all bracketed placeholders and obtain review from qualified legal counsel prior to publication or hosted deployment.

- **Operator:** `[ORGANIZATION_NAME]`
- **Contact:** `[CONTACT_EMAIL]`
- **Effective Date:** `[EFFECTIVE_DATE]`

---

## 1. Overview

The standalone HTML5 dashboard (`dashboard.html`) does not set or read HTTP cookies (`Set-Cookie` or `document.cookie`), does not load third-party advertising or analytics scripts, and does not request remote web fonts or external CDN bundles on page load.

## 2. Browser Storage Inventory

| Storage Mechanism | Key | Category | Purpose | Retention |
|---|---|---|---|---|
| `localStorage` | `foldseek_dashboard_theme` | Strictly Functional (Preference) | Stores the user's chosen dashboard color scheme (`light`, `dark`, or `system`). | Persists locally in the user's browser until cleared by the user. |

No authentication tokens, session identifiers, tracking identifiers, or personal data are written to `localStorage`, `sessionStorage`, or cookies.

## 3. External Network Connections and User Consent

Opening `dashboard.html` produces zero outbound third-party network requests. Outbound HTTPS calls are executed solely after explicit user confirmation via the in-page confirmation dialog:

- `https://search.foldseek.com` (upon confirming `Search Foldseek`)
- `https://files.rcsb.org` or `https://alphafold.ebi.ac.uk` (upon confirming `Overlay Target CIF` when a local WebGL engine is active)

## 4. Managing Local Storage

Users can clear `foldseek_dashboard_theme` at any time via browser site-data or developer storage settings. Disabling `localStorage` does not prevent `dashboard.html` from rendering; the dashboard falls back to the operating system appearance preference (`prefers-color-scheme`).
