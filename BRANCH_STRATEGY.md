# AlignBartender Branch Strategy

## Branch Hierarchy

```
main (protected)
  └── develop (integration branch)
       ├── feature/feature-name
       ├── refactor/module-name
       ├── bugfix/issue-description
       └── hotfix/critical-fix
```

## Branch Descriptions

### `main`
- **Purpose**: Production-ready code
- **Protection**: Protected branch, requires PR approval
- **Updates**: Only via PR from `develop` after thorough testing
- **Tags**: Version tags applied here (v1.0.0, v1.1.0, etc.)

### `develop`
- **Purpose**: Integration branch for ongoing development
- **Protection**: Protected, requires PR approval
- **Updates**: Merges from feature/refactor/bugfix branches
- **State**: Should always be in a working state
- **Testing**: All features tested before merge

### Feature Branches: `feature/*`
- **Purpose**: New feature development
- **Naming**: `feature/descriptive-name`
- **Examples**: 
  - `feature/nextflow-pipeline`
  - `feature/aws-batch-support`
  - `feature/enhanced-qc`
- **Base**: Branch from `develop`
- **Merge to**: `develop` via PR
- **Lifetime**: Deleted after successful merge

### Refactor Branches: `refactor/*`
- **Purpose**: Code restructuring without changing functionality
- **Naming**: `refactor/module-or-component-name`
- **Examples**:
  - `refactor/java-to-nextflow`
  - `refactor/bartender-modules`
- **Base**: Branch from `develop`
- **Merge to**: `develop` via PR
- **Lifetime**: Deleted after successful merge

### Bugfix Branches: `bugfix/*`
- **Purpose**: Fix non-critical bugs
- **Naming**: `bugfix/issue-description`
- **Examples**:
  - `bugfix/barcode-parsing-error`
  - `bugfix/memory-leak`
- **Base**: Branch from `develop`
- **Merge to**: `develop` via PR
- **Lifetime**: Deleted after successful merge

### Hotfix Branches: `hotfix/*`
- **Purpose**: Critical fixes for production issues
- **Naming**: `hotfix/critical-issue`
- **Base**: Branch from `main`
- **Merge to**: Both `main` AND `develop`
- **Lifetime**: Deleted after successful merge

## Workflow

### Starting New Work

```bash
# 1. Update local develop branch
git checkout develop
git pull origin develop

# 2. Create feature branch
git checkout -b feature/my-feature

# 3. Work on your feature
# ... make changes ...
git add .
git commit -m "Description of changes"

# 4. Push to remote
git push -u origin feature/my-feature

# 5. Create Pull Request on GitHub
# Target: develop
# Get code review and approval

# 6. After merge, clean up
git checkout develop
git pull origin develop
git branch -d feature/my-feature
```

### Release to Production

```bash
# 1. Ensure develop is ready
git checkout develop
# Run all tests, verify everything works

# 2. Create PR from develop to main
# Get approval from maintainers

# 3. After merge, tag the release
git checkout main
git pull origin main
git tag -a v1.0.0 -m "Release version 1.0.0"
git push origin v1.0.0
```

### Hotfix Workflow

```bash
# 1. Create hotfix from main
git checkout main
git pull origin main
git checkout -b hotfix/critical-bug

# 2. Fix the issue
# ... make changes ...
git add .
git commit -m "Fix critical bug"

# 3. Push and create PR to main
git push -u origin hotfix/critical-bug
# Create PR to main, get approval, merge

# 4. Also merge to develop
git checkout develop
git pull origin develop
git merge hotfix/critical-bug
git push origin develop

# 5. Clean up
git branch -d hotfix/critical-bug
```

## Best Practices

1. **Keep branches up to date**
   ```bash
   git checkout feature/my-feature
   git fetch origin
   git merge origin/develop
   ```

2. **Write descriptive commit messages**
   - Use present tense ("Add feature" not "Added feature")
   - First line: brief summary (50 chars max)
   - Blank line
   - Detailed explanation if needed

3. **Small, focused PRs**
   - One feature/fix per PR
   - Easier to review and merge
   - Reduces merge conflicts

4. **Test before pushing**
   - Run tests locally
   - Verify code compiles
   - Check for linting errors

5. **Code review**
   - All PRs require review
   - Address feedback promptly
   - Be respectful and constructive

## Current Development Phase

**Phase**: Initial setup and refactoring from Java to Nextflow

**Active Work**:
- Setting up branch structure
- Planning Nextflow pipeline architecture
- Identifying modules for refactoring

**Next Steps**:
1. Document current Java implementation
2. Design Nextflow pipeline structure
3. Create refactor branches for individual modules
4. Implement and test modules
5. Integrate into complete pipeline

## Branch Protection Rules

### `main` branch
- Require pull request reviews before merging (1 approval)
- Require status checks to pass
- Require branches to be up to date before merging
- Do not allow force pushes
- Do not allow deletions

### `develop` branch
- Require pull request reviews before merging (1 approval)
- Require status checks to pass
- Do not allow force pushes
- Do not allow deletions

## Git Configuration

Recommended local git config:

```bash
# Set default branch to develop for new branches
git config branch.autoSetupMerge always

# Always show branch ahead/behind info
git config status.branch true

# Use rebase when pulling
git config pull.rebase true
```

## Questions?

See the [groq-seq-pipeline branch strategy](../groq-seq-pipeline/strategy.md) for more examples and detailed workflows.
