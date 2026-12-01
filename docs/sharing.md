# Sharing decisions

For each contribution, the owner should record three separate decisions in files.csv:

1. May workshop participants access the material?
2. May it be used with the specified external AI services and account settings?
3. May it be released publicly later?

Use approved, restricted or pending. Describe restrictions in notes, including permitted tools or account conditions where relevant. Use status ready only when the listed input is available for the stated use. Otherwise leave status pending.

The owner should approve participant sharing before files enter a repository shared with those participants. The manifest records that decision. It is not an access-control system, and agents may be able to read any file already present in their checkout. Keep files needing narrower access in separate controlled storage until the appropriate workflow is agreed.

A private GitHub repository does not by itself determine how an AI service stores or uses submitted content. Check the actual tool, account and settings. Agree public release, attribution and any publication plans separately with the contributors. An intention to publish eventual results is not advance approval to disclose every input.

Keep large trajectories and model files in agreed storage. List the source, version, owner and access route. Add a checksum when one is available. Check the actual agent environment can retrieve a needed input without putting credentials into the repository.

Retain each source's licence and attribution. This starter does not assign a new licence to contributed material. Publicly viewable code should be checked for reuse terms before copying or adapting it.

Local paths in a manifest are relative to the repository root. The workspace check validates paths and manifest values. It does not verify legal permissions, external service settings, external links or scientific correctness.
