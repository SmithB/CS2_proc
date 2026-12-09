#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Provenance of the CS2_proc code: the git repository, commit, and whether the
working tree matched the commit (as in altimetryData.provenance).  Only tracked
files count: untracked files do not make the tree dirty.

The archive scripts record code_info() in every status file and data file, and
refuse to run from uncommitted or unpushed code unless --allow_dirty is given,
so the commit recorded with the output is the code that made it.
"""

import functools
import os
import re
import subprocess

PACKAGE_DIR = os.path.dirname(os.path.abspath(__file__))
# paths, relative to the repository root, whose state defines the code
CODE_PATHS = ['python/CS2_proc', 'python/scripts', 'python/setup.py']


def _git(*args):
    return subprocess.run(['git', '-C', PACKAGE_DIR, *args], capture_output=True, text=True,
                          check=True).stdout.strip()


def _https(url):
    '''https form of a git remote url (git@github.com:user/repo.git -> https://github.com/user/repo)'''
    m = re.match(r'git@([^:]+):(.+)', url)
    if m:
        url = f'https://{m.group(1)}/{m.group(2)}'
    return re.sub(r'\.git$', '', url)


@functools.lru_cache(maxsize=1)
def code_info():
    '''{"repository", "commit", "commit_url", "branch", "dirty", "pushed"}; values are None outside a git checkout'''
    try:
        top = _git('rev-parse', '--show-toplevel')
        commit = _git('rev-parse', 'HEAD')
        repository = _https(_git('remote', 'get-url', 'origin'))
        branch = _git('rev-parse', '--abbrev-ref', 'HEAD')
        paths = [p for p in CODE_PATHS if os.path.exists(os.path.join(top, p))]
        dirty = bool(subprocess.run(['git', '-C', top, 'status', '--porcelain', '--untracked-files=no',
                                     '--', *paths], capture_output=True, text=True, check=True).stdout.strip())
        pushed = bool(_git('branch', '-r', '--contains', commit))
    except (OSError, subprocess.CalledProcessError):
        return {'repository': None, 'commit': None, 'commit_url': None, 'branch': None, 'dirty': None,
                'pushed': None}
    return {'repository': repository, 'commit': commit, 'commit_url': f'{repository}/tree/{commit}',
            'branch': branch, 'dirty': dirty, 'pushed': pushed}


def commit_string():
    '''the commit, with "-dirty" appended if the working tree differs from it'''
    info = code_info()
    if info['commit'] is None:
        return None
    return info['commit'] + ('-dirty' if info['dirty'] else '')


def require_committed(allow_dirty=False):
    '''code_info(), or exit if the code is uncommitted or the commit is not on the remote'''
    info = code_info()
    problems = []
    if info['commit'] is None:
        problems.append(f'{PACKAGE_DIR} is not in a git checkout')
    else:
        if info['dirty']:
            problems.append(f"uncommitted changes under {', '.join(CODE_PATHS)}")
        if not info['pushed']:
            problems.append(f"commit {info['commit'][:12]} is not on any remote branch (push it first)")
    if problems and not allow_dirty:
        raise SystemExit('refusing to write archive files: ' + '; '.join(problems) +
                         '.  Commit and push, or pass --allow_dirty (the files then record dirty: true).')
    return info
